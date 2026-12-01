/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "presolve/HPresolve.h"

#include "beers/data/env_flag.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "Highs.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsObjectiveFunction.h"
#include "beers/mip/HighsSdRootAggregate.h"
#include "mip/MipTimer.h"
#include "presolve/HighsPostsolveStack.h"
#include "test_kkt/DevKkt.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"

#define ENABLE_SPARSIFY_FOR_LP 0

#define HPRESOLVE_CHECKED_CALL(presolveCall)                           \
  do {                                                                 \
    HPresolve::Result __result = presolveCall;                         \
    if (__result != presolve::HPresolve::Result::kOk) return __result; \
  } while (0)

// Cumulative wall time spent in complementarityBoundTighten across a presolve
// run (the "complementarity presolve" work, interleaved with the generic
// rounds). Global scope (like the other cross-TU profiling globals) so the MIP
// driver can read + reset it to report the presolve timing split.  One per
// thread, like complTiming below: presolves on other threads (PADM lanes,
// sub-MIPs) must not add to the MIP driver's measurement or race with it.
thread_local double hpresolve_compl_time_global = 0.0;

namespace presolve {

#ifndef NDEBUG
void HPresolve::debugPrintRow(HighsPostsolveStack& postsolve_stack,
                              HighsInt row) {
  printf("(row %" HIGHSINT_FORMAT ") %.15g (impl: %.15g) <= ",
         postsolve_stack.getOrigRowIndex(row), model->row_lower_[row],
         impliedRowBounds.getSumLower(row));

  for (const HighsSliceNonzero& nonzero : getSortedRowVector(row)) {
    // for (HighsInt rowiter = rowhead[row]; rowiter != -1; rowiter =
    // ARnext[rowiter]) {
    char colchar =
        model->integrality_[nonzero.index()] == HighsVarType::kInteger ? 'y'
                                                                       : 'x';
    char signchar = nonzero.value() < 0 ? '-' : '+';
    printf("%c%g %c%" HIGHSINT_FORMAT " ", signchar, std::abs(nonzero.value()),
           colchar, postsolve_stack.getOrigColIndex(nonzero.index()));
  }

  printf("<= %.15g (impl: %.15g)\n", model->row_upper_[row],
         impliedRowBounds.getSumUpper(row));
}
#endif

// Env-gated (BEERS_PRESOLVE_TIMING) wall-clock breakdown of the
// complementarity presolve components, accumulated across presolve rounds
// and reported to stderr at the end of each HPresolve::presolve call.
namespace {
// Cost-vs-yield accounting for one presolve family: wall time plus the model
// reductions (rows/cols/nonzeros) that happened while the scope was open.
// Reported under BEERS_PRESOLVE_TIMING alongside the phase wall clocks.
enum PhaseId {
  kPhInitRow = 0,
  kPhInitCol,
  kPhFastLoop,
  kPhParallelRC,
  kPhAggregator,
  kPhSparsify,
  kPhDepEq,
  kPhShrink,
  kPhComplTighten,
  kPhComplProbe,
  kPhScaleMip,
  kPhSetInput,
  kPhCount
};
const char* const kPhaseName[kPhCount] = {
    "initial-rowscan", "initial-colscan", "fast-loop",   "parallel-row-col",
    "aggregator",      "sparsify",        "dependent-eq", "shrink+CSC",
    "compl-tighten",   "compl-probing",   "scale-mip",   "set-input"};
// Phases whose row/col/nnz deltas are not meaningful, so the report prints
// dashes rather than a misleading number: set-input builds the structure and
// reduces nothing, and shrinkProblem resets numDeletedRows/Cols to 0 inside
// its own scope, which would otherwise show up as a large NEGATIVE yield.
constexpr bool kPhaseYieldMeaningless(int p) {
  return p == kPhSetInput || p == kPhShrink;
}
struct PhaseAcc {
  double t = 0.0;
  int64_t rows = 0, cols = 0, nnz = 0, calls = 0;
};

// Read once at load time, never written after: safe to read from any thread,
// and the hot paths (findNonzero, link/unlink) test it without touching the
// thread-local counters below.
const bool complTimingEnabled = std::getenv("BEERS_PRESOLVE_TIMING") != nullptr;

struct ComplPresolveTiming {
  PhaseAcc phase[kPhCount];
  // Primitive work counters: how many times the matrix data structure is
  // touched, so a phase's seconds can be divided by the work it did.
  int64_t nUnlink = 0, nLink = 0, nStoreRowCalls = 0, nStoreRowNz = 0,
          nUpdColImplRows = 0, nUpdColImplNz = 0, nFindNonzero = 0,
          nReinsertEq = 0, nReinsertEqDone = 0;
  double presolve = 0.0, tighten = 0.0, release = 0.0, probing = 0.0;
  double fbbt = 0.0;
  double fastLoop = 0.0, aggregatorT = 0.0, parallelRC = 0.0, sparsifyT = 0.0,
         strengthenT = 0.0, mipPassesT = 0.0;
  // C5 (complRedundancyRelease) and the generic sub-phases of
  // fastPresolveLoop, so the loop's cost can be attributed.
  double redundancy = 0.0;
  double rowSingletonsT = 0.0, changedRowsT = 0.0, doubletonEqT = 0.0,
         colSingletonsT = 0.0, changedColsT = 0.0;
  double genProbingT = 0.0, domColT = 0.0, depEqT = 0.0;
  double conflictSubT = 0.0, enumT = 0.0, shrinkT = 0.0, implIntT = 0.0,
         depFreeColT = 0.0, slacksT = 0.0, scaleMipT = 0.0, mainLoopT = 0.0,
         initialRCT = 0.0, prescanT = 0.0;
  int64_t tightenCalls = 0, tightenRounds = 0, probes = 0;
  int64_t fbbtRounds = 0, fbbtSkipped = 0, fbbtDriedSkips = 0;
  int64_t dualFixExemptFixes = 0;  // bilevel_presolve_compl_dual_fixing fixings
  // Finite member upper bounds committed from the scratch pass (C3), and
  // the commits skipped because the pair's primal side is resolved.
  int64_t memberUbCommits = 0, memberUbSuppressed = 0;
  // complFreeDualUbPass: committed free-dual ubs, passes skipped over
  // budget, and its wall time (always measured: two clock reads per
  // presolve run, reported under -V).
  int64_t freeDualUbCommits = 0, freeDualBudgetSkips = 0;
  double freeDualPassT = 0.0;
  // Anatomy of complementarityProbing: row-propagation sweeps vs the
  // complementarity-pair rule block, plus the static-pair bookkeeping.
  double probeRowT = 0.0, probePairT = 0.0, probeSetupT = 0.0,
         probeRebuildT = 0.0;
  int64_t probeSweeps = 0, probeRowPops = 0, probeStaticPushes = 0,
          probePairRuleCalls = 0, probeRebuilds = 0, probeRebuildScans = 0,
          probeStaticSize = 0;
  int64_t fastLoopCalls = 0, fastLoopIters = 0;
  int64_t redundancyCalls = 0, redundancyScans = 0, redundancyTries = 0,
          redundancyReleases = 0, redundancySkips = 0;
  double now() const {
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
  }
  // Deltas since the previous report, so each HPresolve::presolve call
  // (upper-level, lower-level, KKT model, each restart) reads independently.
  void report() {
    if (!complTimingEnabled) return;
    thread_local ComplPresolveTiming prev;
    ComplPresolveTiming cur = *this;
#define D(f) (cur.f - prev.f)
    fprintf(stderr,
            "[compl-timing] presolve %.3fs | tighten %.3fs (%lld calls, %lld "
            "rounds) | fbbt %.3fs (%lld rounds, %lld skipped) | release %.3fs "
            "| probing %.3fs (%lld probes)\n"
            "[c5-timing] redundancy %.3fs (%lld calls, %lld pair scans, %lld "
            "certificate tries, %lld memo skips, %lld releases)\n"
            "[generic-timing] fastLoop %.3fs (%lld calls, %lld iters) | "
            "aggregator %.3fs | parallelRC "
            "%.3fs | sparsify %.3fs | strengthen %.3fs | mipPasses %.3fs\n"
            "[fastloop-timing] rowSingletons %.3fs | changedRows %.3fs | "
            "doubletonEq %.3fs | colSingletons %.3fs | changedCols %.3fs\n"
            "[maploop-timing] genProbing %.3fs | domCols %.3fs | depEq %.3fs "
            "| conflictSub %.3fs | enumerate %.3fs | shrink %.3fs | implInt "
            "%.3fs | depFreeCols %.3fs | slacks %.3fs | scaleMip %.3fs | "
            "mainLoop %.3fs | initialRowCol %.3fs | complPrescan %.3fs\n",
            D(presolve), D(tighten), (long long)D(tightenCalls),
            (long long)D(tightenRounds), D(fbbt), (long long)D(fbbtRounds),
            (long long)D(fbbtSkipped), D(release), D(probing),
            (long long)D(probes), D(redundancy), (long long)D(redundancyCalls),
            (long long)D(redundancyScans), (long long)D(redundancyTries),
            (long long)D(redundancySkips), (long long)D(redundancyReleases),
            D(fastLoop),
            (long long)D(fastLoopCalls), (long long)D(fastLoopIters),
            D(aggregatorT), D(parallelRC), D(sparsifyT), D(strengthenT),
            D(mipPassesT), D(rowSingletonsT), D(changedRowsT), D(doubletonEqT),
            D(colSingletonsT), D(changedColsT), D(genProbingT), D(domColT),
            D(depEqT), D(conflictSubT), D(enumT), D(shrinkT), D(implIntT),
            D(depFreeColT), D(slacksT), D(scaleMipT), D(mainLoopT),
            D(initialRCT), D(prescanT));
    fprintf(stderr,
            "[compl-dualfix] non-member columns fixed by locks: %lld\n",
            (long long)D(dualFixExemptFixes));
    fprintf(stderr,
            "[probe-anatomy] setup %.3fs | rowSweeps %.3fs (%lld sweeps, %lld "
            "row pops) | pairRules %.3fs (%lld calls, %lld static pushes) | "
            "rebuild %.3fs (%lld calls, %lld pair scans, last |static| %lld)\n",
            D(probeSetupT), D(probeRowT), (long long)D(probeSweeps),
            (long long)D(probeRowPops), D(probePairT),
            (long long)D(probePairRuleCalls), (long long)D(probeStaticPushes),
            D(probeRebuildT), (long long)D(probeRebuilds),
            (long long)D(probeRebuildScans), (long long)cur.probeStaticSize);
    fprintf(stderr,
            "[work-counters] unlink %lld | link %lld | storeRow %lld calls / "
            "%lld nz | updColImpl %lld rows / %lld nz | findNonzero %lld | "
            "reinsertEquation %lld calls / %lld reinserts\n",
            (long long)D(nUnlink), (long long)D(nLink),
            (long long)D(nStoreRowCalls), (long long)D(nStoreRowNz),
            (long long)D(nUpdColImplRows), (long long)D(nUpdColImplNz),
            (long long)D(nFindNonzero), (long long)D(nReinsertEq),
            (long long)D(nReinsertEqDone));
    for (int p = 0; p < kPhCount; ++p) {
      double dt = cur.phase[p].t - prev.phase[p].t;
      if (dt <= 0.0005) continue;
      const long long calls =
          (long long)(cur.phase[p].calls - prev.phase[p].calls);
      if (kPhaseYieldMeaningless(p)) {
        fprintf(stderr,
                "[phase-yield] %-17s %8.3fs  calls %6lld  -rows %8s  -cols "
                "%8s  -nnz %10s\n",
                kPhaseName[p], dt, calls, "-", "-", "-");
        continue;
      }
      fprintf(stderr,
              "[phase-yield] %-17s %8.3fs  calls %6lld  -rows %8lld  -cols "
              "%8lld  -nnz %10lld\n",
              kPhaseName[p], dt, calls,
              (long long)(cur.phase[p].rows - prev.phase[p].rows),
              (long long)(cur.phase[p].cols - prev.phase[p].cols),
              (long long)(cur.phase[p].nnz - prev.phase[p].nnz));
    }
#undef D
    prev = cur;
  }
};
// One set of counters per thread: presolve runs concurrently on several
// threads (the PADM lanes' LP solves, sub-MIPs of the parallel tree), and a
// shared set was a data race.  Every reader -- the BEERS_PRESOLVE_TIMING
// report and complScratchFbbtCounts / complFreeDualCounts for the MIP log --
// reads the counters of the presolve that ran on its own thread.
thread_local ComplPresolveTiming complTiming;

// Certificate strength of complementarityBoundTighten (component C2 of the
// lower-level presolve spec, beers/docs/ll_presolve_spec.md): number
// of scratch interval-tightening (FBBT) rounds run over local copies of the
// hard bounds before the pair rules of each tighten call.  0 restores the
// pre-C2 one-level residual certificates exactly (and skips the scratch pass
// entirely).  Read-once env override.
HighsInt complFbbtRounds() {
  static HighsInt v = [] {
    return (HighsInt)beers::util::beers_env_integer(
        "BEERS_COMPL_FBBT_ROUNDS", 2);
  }();
  return v;
}

// Work budget for the scratch FBBT pass, in matrix-nonzero visits per
// tighten call (the pass costs ~(2K+1)*nnz visits: K activity passes,
// K tighten passes, one final activity pass).  Above the budget the pass is
// skipped and the pair rules fall back to the one-level certificates, so
// huge models never pay for it.
constexpr double kComplFbbtBudget = 1e8;

// Commit hygiene for the finite member upper bounds the scratch pass hands
// over as HARD bounds (complementarityBoundTighten) -- the policy of the
// front end's former stationarity FBBT (C3), kept verbatim: an outward
// relative margin so a bound that cut machinery can meet exactly at the
// optimum is never razor-tight, and a cap above which a "finite" bound is
// numerical noise rather than information.
constexpr double kComplMemberUbMargin = 1e-9;
constexpr double kComplMemberUbCap = 1e14;
// A commit that improves the hard bound by less than this (relative) is
// still made, but does not count as progress: fastPresolveLoop must not be
// re-entered for floating-point dust.
constexpr double kComplMemberUbProgressTol = 1e-6;

// Per-fixing evidence log (stderr, original model indices via the postsolve
// stack) for the complementarity tighten rules; acceptance tooling for the
// scratch-FBBT certificates.
bool complFbbtLog() {
  static bool v = std::getenv("BEERS_COMPL_FBBT_LOG") != nullptr;
  return v;
}

// Time a presolve component into an accumulator (no-op unless
// BEERS_PRESOLVE_TIMING is set).  Usable around HPRESOLVE_CHECKED_CALL.
struct ComplTimeScope {
  double& acc;
  double start;
  bool live = true;
  ComplTimeScope(double& acc)
      : acc(acc), start(complTimingEnabled ? complTiming.now() : 0.0) {}
  // Close the scope early (for a region that ends before its enclosing
  // block does).
  void stop() {
    if (live && complTimingEnabled) acc += complTiming.now() - start;
    live = false;
  }
  ~ComplTimeScope() { stop(); }
};

// Cost-vs-yield scope: times a family AND records the reductions it achieved.
// `snap` is a lambda supplied at the call site (inside an HPresolve member, so
// it can read the private counters) writing deleted rows / deleted cols /
// live nonzeros.
template <typename Snap>
struct PhaseScopeT {
  PhaseAcc& acc;
  Snap snap;
  double t0 = 0.0;
  int64_t r0 = 0, c0 = 0, n0 = 0;
  bool live = true;
  PhaseScopeT(PhaseAcc& acc, Snap snap) : acc(acc), snap(snap) {
    if (!complTimingEnabled) return;
    snap(r0, c0, n0);
    t0 = complTiming.now();
  }
  void stop() {
    if (!live) return;
    live = false;
    if (!complTimingEnabled) return;
    double t1 = complTiming.now();
    int64_t r1, c1, n1;
    snap(r1, c1, n1);
    acc.t += t1 - t0;
    acc.rows += r1 - r0;
    acc.cols += c1 - c0;
    acc.nnz += n0 - n1;
    ++acc.calls;
  }
  ~PhaseScopeT() { stop(); }
};
template <typename Snap>
PhaseScopeT<Snap> makePhaseScope(PhaseAcc& acc, Snap snap) {
  return PhaseScopeT<Snap>(acc, snap);
}
#define BEERS_PHASE_SNAP                                          \
  [&](int64_t& r, int64_t& c, int64_t& n) {                     \
    r = numDeletedRows;                                         \
    c = numDeletedCols;                                         \
    n = static_cast<int64_t>(Avalue.size() - freeslots.size()); \
  }
#define BEERS_PHASE_SCOPE(id) \
  auto beersPhaseScope = makePhaseScope(complTiming.phase[id], BEERS_PHASE_SNAP)

// Per-call anatomy of detectParallelRowsAndCols (env BEERS_PRC_STATS): where the
// time goes (column side vs row side vs the two hash-build passes), how large
// the hash buckets get, how many candidate pairs are actually compared, and how
// many of those comparisons are refused up front by a guard rather than by a
// genuine parallelism failure.
struct ParallelRCStats {
  bool enabled = std::getenv("BEERS_PRC_STATS") != nullptr;
  int calls = 0;
  // per-call fields, reset in start()
  double t0 = 0.0, tHash = 0.0, tCol = 0.0, tRow = 0.0;
  double tAlloc = 0.0, tPass1 = 0.0, tPass2 = 0.0, tPow = 0.0;
  int64_t colsSeen = 0, colCands = 0, colBucketMax = 0, colRefusedMember = 0,
          colRefusedSize = 0, colParallelChecks = 0, colFindNz = 0,
          colSuccess = 0, colMemberSkipped = 0;
  int64_t rowsSeen = 0, rowCands = 0, rowBucketMax = 0, rowRefusedSize = 0,
          rowParallelChecks = 0, rowFindNz = 0, rowSuccess = 0,
          rowMemberSkipped = 0;
  int64_t rowRefusedSingletonRule = 0, rowRefusedLpBasis = 0,
          rowPureSingleton = 0, rowMaxBucketCore = -1;
  // Change witness vs the previous call on the SAME HPresolve object: the
  // hashes are a pure function of the row/column's own nonzeros (plus the
  // singleton status of the columns it meets), so comparing them against the
  // previous call's is an exact test of "did this row/column change".
  const void* owner = nullptr;
  int64_t prevNumRow = -1, prevNumCol = -1;
  std::vector<std::uint64_t> prevRowHash, prevColHash;
  bool haveWitness = false;
  int64_t rowsCmp = 0, rowsSame = 0, colsCmp = 0, colsSame = 0;
  int64_t nnzTotal = 0, nnzChangedRows = 0, nnzComplRow = 0, nnzMemberCol = 0;
  // reductions achieved by the whole call (not just bucket merges)
  int64_t delRowsCall = 0, delColsCall = 0;
  double now() const {
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
  }
  void start() {
    if (!enabled) return;
    ++calls;
    tHash = tCol = tRow = tAlloc = tPass1 = tPass2 = tPow = 0.0;
    colsSeen = colCands = colBucketMax = colRefusedMember = colRefusedSize =
        colParallelChecks = colFindNz = colSuccess = colMemberSkipped = 0;
    rowsSeen = rowCands = rowBucketMax = rowRefusedSize = rowParallelChecks =
        rowFindNz = rowSuccess = rowMemberSkipped = 0;
    rowRefusedSingletonRule = rowRefusedLpBasis = rowPureSingleton = 0;
    rowMaxBucketCore = -1;
    rowsCmp = rowsSame = colsCmp = colsSame = 0;
    nnzTotal = nnzChangedRows = nnzComplRow = nnzMemberCol = 0;
    delRowsCall = delColsCall = 0;
    haveWitness = false;
    t0 = now();
  }
  void report(int64_t numCol, int64_t numRow) const {
    if (!enabled) return;
    fprintf(stderr,
            "[prc #%d] hash %.3fs (alloc %.3fs, pass1 %.3fs, pow %.3fs, "
            "pass2 %.3fs) | "
            "cols %.3fs | rows %.3fs\n"
            "[prc #%d]  COL live %lld (member-skipped %lld) cands %lld "
            "(max bucket %lld, mean %.2f) refused: member %lld size %lld | "
            "parallel-checks %lld findNz %lld | reductions %lld\n"
            "[prc #%d]  ROW live %lld (member-skipped %lld, pure-singleton "
            "%lld) cands %lld (max bucket %lld [core %lld], mean %.2f) "
            "refused: size %lld singleton-rule %lld lp-basis %lld | "
            "parallel-checks %lld findNz %lld | reductions %lld\n",
            calls, tHash, tAlloc, tPass1, tPow, tPass2, tCol, tRow, calls,
            (long long)colsSeen,
            (long long)colMemberSkipped, (long long)colCands,
            (long long)colBucketMax,
            colsSeen ? (double)colCands / (double)colsSeen : 0.0,
            (long long)colRefusedMember, (long long)colRefusedSize,
            (long long)colParallelChecks, (long long)colFindNz,
            (long long)colSuccess, calls, (long long)rowsSeen,
            (long long)rowMemberSkipped, (long long)rowPureSingleton,
            (long long)rowCands, (long long)rowBucketMax,
            (long long)rowMaxBucketCore,
            rowsSeen ? (double)rowCands / (double)rowsSeen : 0.0,
            (long long)rowRefusedSize, (long long)rowRefusedSingletonRule,
            (long long)rowRefusedLpBasis, (long long)rowParallelChecks,
            (long long)rowFindNz, (long long)rowSuccess);
    fprintf(stderr,
            "[prc #%d]  CHANGE nnz %lld (compl-row %lld, member-col %lld) | "
            "witness %s rows %lld/%lld unchanged, cols %lld/%lld unchanged, "
            "nnz in changed rows %lld | call deletions: rows %lld cols %lld\n",
            calls, (long long)nnzTotal, (long long)nnzComplRow,
            (long long)nnzMemberCol, haveWitness ? "yes" : "no",
            (long long)rowsSame, (long long)rowsCmp, (long long)colsSame,
            (long long)colsCmp, (long long)nnzChangedRows,
            (long long)delRowsCall, (long long)delColsCall);
    (void)numCol;
    (void)numRow;
  }
};
ParallelRCStats prcStats;
}  // namespace

void complScratchFbbtCounts(int64_t& calls, int64_t& budget_skips,
                            int64_t& dried_skips, int64_t& member_ub_commits,
                            int64_t& member_ub_suppressed) {
  calls = complTiming.tightenCalls;
  budget_skips = complTiming.fbbtSkipped;
  dried_skips = complTiming.fbbtDriedSkips;
  member_ub_commits = complTiming.memberUbCommits;
  member_ub_suppressed = complTiming.memberUbSuppressed;
}

void complFreeDualCounts(int64_t& ub_commits, int64_t& budget_skips,
                         double& secs) {
  ub_commits = complTiming.freeDualUbCommits;
  budget_skips = complTiming.freeDualBudgetSkips;
  secs = complTiming.freeDualPassT;
}

bool HPresolve::okSetInput(HighsLp& model_, const HighsOptions& options_,
                           const HighsInt presolve_reduction_limit,
                           HighsTimer* timer) {
  model = &model_;
  options = &options_;
  this->timer = timer;
  // Times the construction of the internal matrix representation (splay row
  // trees + column lists + activity bookkeeping).  The row/col/nnz columns of
  // this phase are meaningless (nothing is reduced here) -- read only its
  // wall clock.
  numDeletedRows = 0;
  numDeletedCols = 0;
  BEERS_PHASE_SCOPE(kPhSetInput);

  if (!okResize(colLowerSource, model->num_col_, HighsInt{-1})) return false;
  if (!okResize(colUpperSource, model->num_col_, HighsInt{-1})) return false;
  if (!okResize(implColLower, model->num_col_, -kHighsInf)) return false;
  if (!okResize(implColUpper, model->num_col_, kHighsInf)) return false;
  if (!okResize(colImplSourceByRow, model->num_row_)) return false;
  if (!okResize(implRowDualSourceByCol, model->num_col_)) return false;
  if (!okResize(rowDualLower, model->num_row_, -kHighsInf)) return false;
  if (!okResize(rowDualUpper, model->num_row_, kHighsInf)) return false;
  if (!okResize(implRowDualLower, model->num_row_, -kHighsInf)) return false;
  if (!okResize(implRowDualUpper, model->num_row_, kHighsInf)) return false;
  if (!okResize(rowDualUpperSource, model->num_row_, HighsInt{-1}))
    return false;
  if (!okResize(rowDualLowerSource, model->num_row_, HighsInt{-1}))
    return false;

  for (HighsInt i = 0; i != model->num_row_; ++i) {
    if (model->row_lower_[i] == -kHighsInf) rowDualUpper[i] = 0;
    if (model->row_upper_[i] == kHighsInf) rowDualLower[i] = 0;
  }

  if (mipsolver == nullptr) {
    primal_feastol = options->primal_feasibility_tolerance;
    model->integrality_.assign(model->num_col_, HighsVarType::kContinuous);
  } else
    primal_feastol = options->mip_feasibility_tolerance;

  // Round the integer column bounds before the matrix build below sums them
  // into the row activity bounds (upstream HiGHS PR 3272).  A crossing it
  // finds is reported by the second call in HPresolve::presolve.
  checkOriginalModelBounds();

  if (model_.a_matrix_.isRowwise()) {
    // Does this even happen?
    assert(model_.a_matrix_.isColwise());
    if (!okFromCSR(model->a_matrix_.value_, model->a_matrix_.index_,
                   model->a_matrix_.start_))
      return false;
  } else {
    if (!okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                   model->a_matrix_.start_))
      return false;
  }

  // initialize everything as changed, but do not add all indices
  // since the first thing presolve will do is a scan for easy reductions
  // of each row and column and set the flag of processed columns to false
  // from then on they are added to the vector whenever there are changes
  if (!okResize(changedRowFlag, model->num_row_, uint8_t{1})) return false;
  if (!okResize(rowDeleted, model->num_row_)) return false;
  if (!okReserve(changedRowIndices, model->num_row_)) return false;
  if (!okResize(changedColFlag, model->num_col_, uint8_t{1})) return false;
  if (!okResize(colDeleted, model->num_col_)) return false;
  // Mark columns participating in complementarity pairs so that presolve does
  // not substitute them out or fix them (which would destroy the pair).
  complColFixValue.clear();
  complFbbtDried = false;
  if (!model->bilevel_.pairs.empty()) {
    if (!okResize(colComplMember, model->num_col_)) return false;
    if (!okResize(colBoundPairPrimal, model->num_col_)) return false;
    for (const auto& pair : model->bilevel_.pairs) {
      const HighsInt s_col = pair.first, lam_col = pair.second;
      if (s_col >= 0 && s_col < model->num_col_) {
        colComplMember[s_col] = 1;
        // A pair whose residual is measured from a NONZERO reference bound
        // is not scale-invariant: bound_val is a snapshot in the column's
        // original units, so any pure column scaling (which the zero-set
        // defence deliberately ignores) silently changes the pair's
        // meaning.  Flag such primals so scaleMIP and the integer-scaling
        // reduction skip them.
        if (pair.at_upper || pair.bound_val != 0.0)
          colBoundPairPrimal[s_col] = 1;
      }
      if (lam_col >= 0 && lam_col < model->num_col_) colComplMember[lam_col] = 1;
    }
  }
  // Row-based complementarity pairs (row_i, lambda_i): protect both the row
  // (branched on -- forced active) and its dual column from presolve removal.
  if (!model->bilevel_.row_pairs.empty()) {
    if (!okResize(rowComplMember, model->num_row_)) return false;
    if (!okResize(colComplMember, model->num_col_)) return false;
    if (!okResize(rowComplDual, model->num_row_)) return false;
    std::fill(rowComplDual.begin(), rowComplDual.end(), HighsInt{-1});
    for (const auto& pair : model->bilevel_.row_pairs) {
      if (pair.first >= 0 && pair.first < model->num_row_) {
        rowComplMember[pair.first] = 1;
        rowComplDual[pair.first] = pair.second;
      }
      if (pair.second >= 0 && pair.second < model->num_col_)
        colComplMember[pair.second] = 1;
    }
  }
  if (!okReserve(changedColIndices, model->num_col_)) return false;
  if (!okReserve(liftingOpportunities, model->num_row_)) return false;
  if (!okResize(singleEquationChecked, model->num_row_)) return false;
  numDeletedCols = 0;
  numDeletedRows = 0;
  // initialize substitution opportunities
  for (HighsInt row = 0; row != model->num_row_; ++row) {
    if (!isDualImpliedFree(row)) continue;
    if (isComplRow(row)) continue;  // never substitute through a complementarity row
    for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
      if (isImpliedFree(nonzero.index()))
        substitutionOpportunities.emplace_back(row, nonzero.index());
    }
  }
  // Take value passed in as reduction limit, allowing different
  // values to be used for initial presolve, and after restart
  reductionLimit =
      presolve_reduction_limit < 0 ? kHighsSize_tInf : presolve_reduction_limit;
  if (options->presolve != kHighsOffString &&
      reductionLimit < kHighsSize_tInf) {
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "HPresolve::okSetInput reductionLimit = %d\n",
                static_cast<int>(reductionLimit));
  }
  return true;
}

// for MIP presolve
bool HPresolve::okSetInput(HighsMipSolver& mipsolver,
                           const HighsInt presolve_reduction_limit) {
  this->mipsolver = &mipsolver;

  // Orig-space mask of the follower's free duals (complFreeDualUbPass),
  // read from orig_model_ -- never from the presolved copy -- and refused
  // on a width mismatch.  A sub-MIP never sees the list (loadModel clears
  // bilevel_, runMipPresolve clears it off presolvedModel), so the mask
  // stays empty there, as for any plain MIP.
  complFreeDualOrig_.clear();
  {
    const HighsLp& om = *mipsolver.orig_model_;
    const auto& fd = om.bilevel_.follower_free_duals;
    if (!fd.empty() && fd.published_num_col == om.num_col_) {
      complFreeDualOrig_.assign(om.num_col_, 0);
      for (const HighsInt c : fd.cols)
        if (c >= 0 && c < om.num_col_) complFreeDualOrig_[c] = 1;
    }
  }

  probingContingent = 1000;
  probingNumDelCol = 0;
  numProbed = 0;
  numProbes.assign(mipsolver.numCol(), 0);

  if (mipsolver.model_ != &mipsolver.mipdata_->presolvedModel) {
    mipsolver.mipdata_->presolvedModel = *mipsolver.model_;
    mipsolver.model_ = &mipsolver.mipdata_->presolvedModel;
  } else {
    mipsolver.mipdata_->presolvedModel.col_lower_ =
        mipsolver.mipdata_->getDomain().col_lower_;
    mipsolver.mipdata_->presolvedModel.col_upper_ =
        mipsolver.mipdata_->getDomain().col_upper_;
  }

  return okSetInput(mipsolver.mipdata_->presolvedModel, *mipsolver.options_mip_,
                    presolve_reduction_limit, &mipsolver.timer_);
}

bool HPresolve::rowCoefficientsIntegral(HighsInt row, double scale) const {
  for (const HighsSliceNonzero& nz : getRowVector(row)) {
    if (fractionality(nz.value() * scale) > options->small_matrix_value)
      return false;
  }

  return true;
}

bool HPresolve::isLowerImplied(HighsInt col) const {
  return (model->col_lower_[col] == -kHighsInf ||
          implColLower[col] >= model->col_lower_[col] - primal_feastol);
}

bool HPresolve::isLowerStrictlyImplied(HighsInt col, double* tolerance) const {
  return (model->col_lower_[col] == -kHighsInf ||
          implColLower[col] >
              model->col_lower_[col] +
                  (tolerance != nullptr ? *tolerance : primal_feastol));
}

bool HPresolve::isUpperImplied(HighsInt col) const {
  return (model->col_upper_[col] == kHighsInf ||
          implColUpper[col] <= model->col_upper_[col] + primal_feastol);
}

bool HPresolve::isUpperStrictlyImplied(HighsInt col, double* tolerance) const {
  return (model->col_upper_[col] == kHighsInf ||
          implColUpper[col] <
              model->col_upper_[col] -
                  (tolerance != nullptr ? *tolerance : primal_feastol));
}

bool HPresolve::isStrictlyImpliedForDual(HighsInt col,
                                         bool isLowerBound) const {
  // checks whether the lower (upper) bound of a column is strictly implied by
  // the rows; then the bound is never active, the reduced cost of the column
  // cannot be positive (negative), and the dual constraint of the column has
  // the side sum_i a_ij y_i >= (<=) c_j. for singleton columns, a bound that
  // is implied within the primal feasibility tolerance suffices.
  double impliedMargin = colsize[col] != 1 ? primal_feastol : -primal_feastol;
  return isLowerBound ? isLowerStrictlyImplied(col, &impliedMargin)
                      : isUpperStrictlyImplied(col, &impliedMargin);
}

bool HPresolve::isImpliedFree(HighsInt col) const {
  return isLowerImplied(col) && isUpperImplied(col);
}

// "Bound redundant" for DUAL consumers.  isLowerImplied/isUpperImplied answer
// a primal question ("is the column bound implied by the rows?"), but
// modifyImpliedRowDualBound turns the answer into a statement about the SIGN
// OF A ROW DUAL by LP complementary slackness -- a dual reduction, unsound
// while complementarity is enforced by branching rather than by the LP (see
// hasComplementarity()).  A complementarity MEMBER must therefore never be
// reported redundant on the strength of a recorded implied bound; only a
// genuinely infinite hard bound counts.
//
// KEEP THIS GUARD EXPLICIT even though it is currently equivalent to the
// plain predicates (changeImplColLower/Upper refuse to record for members):
// the exclusion is the soundness statement; the recording block is merely
// why it costs nothing today.
// (rationale + measurements: docs/internal/misc.md)
bool HPresolve::isLowerImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_lower_[col] == -kHighsInf;
  return isLowerImplied(col);
}

bool HPresolve::isUpperImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_upper_[col] == kHighsInf;
  return isUpperImplied(col);
}

bool HPresolve::capacityGuard() const {
  return mipsolver != nullptr && !mipsolver->submip &&
         mipsolver->orig_model_ != nullptr &&
         !mipsolver->orig_model_->bilevel_.sd_capbound.links.empty();
}

bool HPresolve::capacityGuardKeepsCol(
    const HighsPostsolveStack& postsolve_stack, HighsInt col) const {
  if (!capacityGuard()) return false;
  const HighsInt orig = postsolve_stack.getOrigColIndex(col);
  const HighsInt firstDual =
      mipsolver->orig_model_->bilevel_.sd_capbound.orig_first_dual_col;
  // Only an untransformed PRIMAL column (leader or follower primal) may be
  // fixed by an objective argument: fixing it restricts primal columns only
  // (docs/sd_capacity_bound.md, class (P)).  A dual-block column (which
  // includes every link's h and u), a transformed column (shifted, scaled
  // or a merge of parallel columns, possibly of both blocks) and any column
  // when the block boundary is unknown are kept.
  return firstDual < 0 || orig < 0 || orig >= firstDual ||
         postsolve_stack.origColTransformed(orig);
}

bool HPresolve::isDualImpliedFree(HighsInt row) const {
  return isEquation(row) ||
         (model->row_upper_[row] != kHighsInf &&
          implRowDualUpper[row] <= options->dual_feasibility_tolerance) ||
         (model->row_lower_[row] != -kHighsInf &&
          implRowDualLower[row] >= -options->dual_feasibility_tolerance);
}

void HPresolve::dualImpliedFreeGetRhsAndRowType(
    HighsInt row, double& rhs, HighsPostsolveStack::RowType& rowType,
    bool relaxRowDualBounds) {
  assert(isDualImpliedFree(row));
  if (isEquation(row)) {
    rowType = HighsPostsolveStack::RowType::kEq;
    rhs = model->row_upper_[row];
  } else if (model->row_upper_[row] != kHighsInf &&
             implRowDualUpper[row] <= options->dual_feasibility_tolerance) {
    rowType = HighsPostsolveStack::RowType::kLeq;
    rhs = model->row_upper_[row];
    if (relaxRowDualBounds) changeRowDualUpper(row, kHighsInf);
  } else {
    rowType = HighsPostsolveStack::RowType::kGeq;
    rhs = model->row_lower_[row];
    if (relaxRowDualBounds) changeRowDualLower(row, -kHighsInf);
  }
}

bool HPresolve::isEquation(HighsInt row) const {
  return (model->row_lower_[row] == model->row_upper_[row]);
}

bool HPresolve::isRanged(HighsInt row) const {
  return (model->row_lower_[row] != -kHighsInf &&
          model->row_upper_[row] != kHighsInf);
}

bool HPresolve::isRedundant(HighsInt row) const {
  return (impliedRowBounds.getSumLower(row) >=
              model->row_lower_[row] - primal_feastol &&
          impliedRowBounds.getSumUpper(row) <=
              model->row_upper_[row] + primal_feastol);
}

bool HPresolve::yieldsImpliedLowerBound(HighsInt row, double val) const {
  return ((val < 0 && model->row_upper_[row] != kHighsInf) ||
          (val > 0 && model->row_lower_[row] != -kHighsInf));
}

bool HPresolve::yieldsImpliedUpperBound(HighsInt row, double val) const {
  return yieldsImpliedLowerBound(row, -val);
}

bool HPresolve::isImpliedEquationAtLower(HighsInt row) const {
  // if the implied lower bound on a row dual is strictly positive then the row
  // is an implied equation (using its lower bound) due to complementary
  // slackness
  return model->row_lower_[row] != -kHighsInf &&
         implRowDualLower[row] > options->dual_feasibility_tolerance;
}

bool HPresolve::isImpliedEquationAtUpper(HighsInt row) const {
  // if the implied upper bound on a row dual is strictly negative then the row
  // is an implied equation (using its upper bound) due to complementary
  // slackness
  return model->row_upper_[row] != kHighsInf &&
         implRowDualUpper[row] < -options->dual_feasibility_tolerance;
}

HPresolve::StatusResult HPresolve::isImpliedIntegral(HighsInt col) {
  // check if the integer constraint on a variable is implied by the model
  assert(model->integrality_[col] == HighsVarType::kInteger);

  bool runDualDetection = true;

  for (const HighsSliceNonzero& nz : getColumnVector(col)) {
    // if not all other columns are integer, skip row and also do not try the
    // dual detection in the second loop as it must hold for all rows
    if (rowsize[nz.index()] < 2 ||
        rowsizeInteger[nz.index()] < rowsize[nz.index()]) {
      runDualDetection = false;
      continue;
    }

    // Dual-implied equation substitution is unsound under complementarity
    // (see checkUpdateColImpliedBounds); fall back to the honest row bounds so
    // that rowUpper == rowLower below means a GENUINE equation.  This path is
    // the sharpest of the three: a fractionality mismatch on a merely
    // dual-implied "equation" would return kPrimalInfeasible for the whole
    // model.
    const bool dual_implied_ok = !dualReductionsBanned();
    double rowLower = (dual_implied_ok && isImpliedEquationAtUpper(nz.index()))
                          ? model->row_upper_[nz.index()]
                          : model->row_lower_[nz.index()];

    double rowUpper = (dual_implied_ok && isImpliedEquationAtLower(nz.index()))
                          ? model->row_lower_[nz.index()]
                          : model->row_upper_[nz.index()];

    if (rowUpper == rowLower) {
      // if there is an equation the dual detection does not need to be tried
      runDualDetection = false;
      double scale = 1.0 / nz.value();

      if (!rowCoefficientsIntegral(nz.index(), scale)) continue;

      if (fractionality(rowLower * scale) > primal_feastol)
        return StatusResult(Result::kPrimalInfeasible);

      return StatusResult(true);
    }
  }

  if (!runDualDetection) return StatusResult(false);

  for (const HighsSliceNonzero& nz : getColumnVector(col)) {
    double scale = 1.0 / nz.value();
    // if row coefficients are not integral, variable is not (implied) integral
    if (!rowCoefficientsIntegral(nz.index(), scale)) return StatusResult(false);
    if (model->row_upper_[nz.index()] != kHighsInf) {
      // right-hand side: scale, round down and unscale again
      double rUpper =
          std::abs(nz.value()) *
          std::floor(model->row_upper_[nz.index()] * std::abs(scale) +
                     primal_feastol);
      // check if modification is large enough
      if (std::abs(model->row_upper_[nz.index()] - rUpper) >
          options->small_matrix_value) {
        // update right-hand side and mark row as changed
        model->row_upper_[nz.index()] = rUpper;
        markChangedRow(nz.index());
      }
    }
    if (model->row_lower_[nz.index()] != -kHighsInf) {
      // left-hand side: scale, round up and unscale again
      double rLower =
          std::abs(nz.value()) *
          std::ceil(model->row_lower_[nz.index()] * std::abs(scale) -
                    primal_feastol);
      // check if modification is large enough
      if (std::abs(model->row_lower_[nz.index()] - rLower) >
          options->small_matrix_value) {
        // update left-hand side and mark row as changed
        model->row_lower_[nz.index()] = rLower;
        markChangedRow(nz.index());
      }
    }
  }

  return StatusResult(true);
}

HPresolve::StatusResult HPresolve::isImpliedInteger(HighsInt col) const {
  // check if a continuous variable is implied integer
  assert(model->integrality_[col] == HighsVarType::kContinuous);

  bool runDualDetection = true;

  for (const HighsSliceNonzero& nz : getColumnVector(col)) {
    // if not all other columns are integer, skip row and also do not try the
    // dual detection in the second loop as it must hold for all rows
    if (rowsize[nz.index()] < 2 ||
        rowsizeInteger[nz.index()] + rowsizeImplInt[nz.index()] <
            rowsize[nz.index()] - 1) {
      runDualDetection = false;
      continue;
    }

    // Dual-implied equation substitution is unsound under complementarity
    // (see checkUpdateColImpliedBounds); use the honest row bounds so that
    // rowUpper == rowLower below means a GENUINE equation.  Otherwise a
    // continuous column can be declared implied-integer off a tightness that
    // only holds on the LP's optimal face.
    const bool dual_implied_ok = !dualReductionsBanned();
    double rowLower = (dual_implied_ok && isImpliedEquationAtUpper(nz.index()))
                          ? model->row_upper_[nz.index()]
                          : model->row_lower_[nz.index()];

    double rowUpper = (dual_implied_ok && isImpliedEquationAtLower(nz.index()))
                          ? model->row_lower_[nz.index()]
                          : model->row_upper_[nz.index()];

    if (rowUpper == rowLower) {
      // if there is an equation the dual detection does not need to be tried
      runDualDetection = false;
      double scale = 1.0 / nz.value();

      if (fractionality(rowLower * scale) > primal_feastol) continue;

      if (!rowCoefficientsIntegral(nz.index(), scale)) continue;

      return StatusResult(true);
    }
  }

  // The dual detection below only shows that SOME optimal solution has the
  // column integral (an existence argument); the capacity guard (#182)
  // refuses it.
  if (capacityGuard()) return StatusResult(false);

  if (!runDualDetection) return StatusResult(false);

  if ((model->col_lower_[col] != -kHighsInf &&
       fractionality(model->col_lower_[col]) > options->small_matrix_value) ||
      (model->col_upper_[col] != kHighsInf &&
       fractionality(model->col_upper_[col]) > options->small_matrix_value))
    return StatusResult(false);

  for (const HighsSliceNonzero& nz : getColumnVector(col)) {
    double scale = 1.0 / nz.value();
    if (model->row_upper_[nz.index()] != kHighsInf &&
        fractionality(model->row_upper_[nz.index()] * scale) > primal_feastol)
      return StatusResult(false);

    if (model->row_lower_[nz.index()] != -kHighsInf &&
        fractionality(model->row_lower_[nz.index()] * scale) > primal_feastol)
      return StatusResult(false);

    if (!rowCoefficientsIntegral(nz.index(), scale)) return StatusResult(false);
  }

  return StatusResult(true);
}

HPresolve::StatusResult HPresolve::convertImpliedInteger(HighsInt col,
                                                         HighsInt row,
                                                         bool skipInputChecks) {
  // return if column was deleted
  if (colDeleted[col]) return StatusResult(false);

  // Never convert a complementarity pair member.  Implicit-integer columns
  // may later be shifted by transformColumn with a nonzero offset (see
  // colPresolve), which moves the member's zero point: the stored pair would
  // then encode (s - lb)*lambda = 0 instead of s*lambda = 0.  This guard must
  // sit above the skipInputChecks early-out because some callers bypass the
  // input checks entirely.
  if (isComplMember(col)) return StatusResult(false);

  // return if column is not continuous or cannot be converted to an implied
  // integer
  if (!skipInputChecks) {
    if (model->integrality_[col] != HighsVarType::kContinuous)
      return StatusResult(false);
    StatusResult impliedInteger = isImpliedInteger(col);
    if (!impliedInteger) return impliedInteger;
  }

  // convert to implied integer
  model->integrality_[col] = HighsVarType::kImplicitInteger;
  complC5TouchCol(col);

  if (row != -1) {
    // use row index supplied by caller (e.g. singleton)
    ++rowsizeImplInt[row];
  } else {
    // iterate over rows
    for (const HighsSliceNonzero& nonzero : getColumnVector(col))
      ++rowsizeImplInt[nonzero.index()];
  }

  // Potentially strengthen existing bound using implied bounds
  // If not done then there may be a stronger fractional
  // implied bound for a non-continuous column, which causes
  // errors in rules downstream that assume integrality.
  // changeColBounds will perform rounding
  double newLower = model->col_lower_[col];
  double newUpper = model->col_upper_[col];
  if (implColLower[col] > newLower + primal_feastol)
    newLower = implColLower[col];
  if (implColUpper[col] < newUpper - primal_feastol)
    newUpper = implColUpper[col];
  // round and update bounds
  return StatusResult(changeColBounds(col, newLower, newUpper));
}

void HPresolve::link(HighsInt pos) {
  ++matrix_edits_;
  if (complTimingEnabled) ++complTiming.nLink;
  complC5TouchRow(Arow[pos]);
  complC5TouchCol(Acol[pos]);
  Anext[pos] = colhead[Acol[pos]];
  Aprev[pos] = -1;
  colhead[Acol[pos]] = pos;
  if (Anext[pos] != -1) Aprev[Anext[pos]] = pos;

  ++colsize[Acol[pos]];

  ARleft[pos] = -1;
  ARright[pos] = -1;
  auto get_row_left = [&](HighsInt pos) -> HighsInt& { return ARleft[pos]; };
  auto get_row_right = [&](HighsInt pos) -> HighsInt& { return ARright[pos]; };
  auto get_row_key = [&](HighsInt pos) { return Acol[pos]; };
  highs_splay_link(pos, rowroot[Arow[pos]], get_row_left, get_row_right,
                   get_row_key);

  impliedRowBounds.add(Arow[pos], Acol[pos], Avalue[pos]);
  impliedDualRowBounds.add(Acol[pos], Arow[pos], Avalue[pos]);
  ++rowsize[Arow[pos]];
  if (model->integrality_[Acol[pos]] == HighsVarType::kInteger)
    ++rowsizeInteger[Arow[pos]];
  else if (model->integrality_[Acol[pos]] == HighsVarType::kImplicitInteger)
    ++rowsizeImplInt[Arow[pos]];
}

void HPresolve::unlink(HighsInt pos) {
  ++matrix_edits_;
  if (complTimingEnabled) ++complTiming.nUnlink;
  complC5TouchRow(Arow[pos]);
  complC5TouchCol(Acol[pos]);
  HighsInt next = Anext[pos];
  HighsInt prev = Aprev[pos];

  if (next != -1) Aprev[next] = prev;

  if (prev != -1)
    Anext[prev] = next;
  else
    colhead[Acol[pos]] = next;
  --colsize[Acol[pos]];

  if (!colDeleted[Acol[pos]]) {
    if (colsize[Acol[pos]] == 1)
      singletonColumns.push_back(Acol[pos]);
    else
      markChangedCol(Acol[pos]);

    impliedDualRowBounds.remove(Acol[pos], Arow[pos], Avalue[pos]);
  }

  auto get_row_left = [&](HighsInt pos) -> HighsInt& { return ARleft[pos]; };
  auto get_row_right = [&](HighsInt pos) -> HighsInt& { return ARright[pos]; };
  auto get_row_key = [&](HighsInt pos) { return Acol[pos]; };
  highs_splay_unlink(pos, rowroot[Arow[pos]], get_row_left, get_row_right,
                     get_row_key);
  --rowsize[Arow[pos]];
  if (model->integrality_[Acol[pos]] == HighsVarType::kInteger)
    --rowsizeInteger[Arow[pos]];
  else if (model->integrality_[Acol[pos]] == HighsVarType::kImplicitInteger)
    --rowsizeImplInt[Arow[pos]];

  if (!rowDeleted[Arow[pos]]) {
    if (rowsize[Arow[pos]] == 1)
      singletonRows.push_back(Arow[pos]);
    else
      markChangedRow(Arow[pos]);
    impliedRowBounds.remove(Arow[pos], Acol[pos], Avalue[pos]);
  }

  // remove implied bounds on row duals that where implied by this column's dual
  // constraint
  resetRowDualImpliedBoundsDerivedFromCol(Acol[pos]);

  // remove implied bounds on columns that where implied by this row
  resetColImpliedBoundsDerivedFromRow(Arow[pos]);

  // modifications to row invalidate lifting opportunities
  clearLiftingOpportunities(Arow[pos]);

  // remove non-zero
  Avalue[pos] = 0;

  freeslots.push_back(pos);
}

void HPresolve::markChangedRow(HighsInt row) {
  complC5TouchRow(row);
  if (!changedRowFlag[row]) {
    changedRowIndices.push_back(row);
    changedRowFlag[row] = true;
  }
  singleEquationChecked[row] = false;
}

void HPresolve::markChangedCol(HighsInt col) {
  complC5TouchCol(col);
  if (!changedColFlag[col]) {
    changedColIndices.push_back(col);
    changedColFlag[col] = true;
  }
  for (const auto& nz : getColumnVector(col))
    singleEquationChecked[nz.index()] = false;
}

double HPresolve::getMaxAbsColVal(HighsInt col) const {
  double maxVal = 0.0;

  for (const auto& nz : getColumnVector(col))
    maxVal = std::max(std::abs(nz.value()), maxVal);

  return maxVal;
}

double HPresolve::getMaxAbsRowVal(HighsInt row) const {
  double maxVal = 0.0;

  for (const auto& nz : getRowVector(row))
    maxVal = std::max(std::abs(nz.value()), maxVal);

  return maxVal;
}

bool HPresolve::checkUpdateRowDualImpliedBounds(HighsInt col,
                                                double* dualRowLower,
                                                double* dualRowUpper) const {
  // check if implied bounds of row duals in given column can be updated (i.e.
  // dual row has finite bounds and number of infinite contributions to
  // corresponding activity bounds is at most one)

  // if the column has an infinite lower bound the reduced cost cannot be
  // positive, i.e. the column corresponds to a <= constraint in the dual with
  // right hand side -cost which becomes a >= constraint with side +cost.
  // Furthermore, we can ignore strictly redundant primal
  // column bounds and treat them as if they are infinite
  double myDualRowLower =
      isStrictlyImpliedForDual(col, true) ? model->col_cost_[col] : -kHighsInf;

  double myDualRowUpper =
      isStrictlyImpliedForDual(col, false) ? model->col_cost_[col] : kHighsInf;

  if (dualRowLower != nullptr) *dualRowLower = myDualRowLower;
  if (dualRowUpper != nullptr) *dualRowUpper = myDualRowUpper;

  return (myDualRowLower != -kHighsInf &&
          impliedDualRowBounds.getNumInfSumUpperOrig(col) <= 1) ||
         (myDualRowUpper != kHighsInf &&
          impliedDualRowBounds.getNumInfSumLowerOrig(col) <= 1);
}

void HPresolve::updateRowDualImpliedBounds(HighsInt row, HighsInt col,
                                           double val) {
  // propagate implied row dual bound
  double dualRowLower, dualRowUpper;
  if (!checkUpdateRowDualImpliedBounds(col, &dualRowLower, &dualRowUpper))
    return;

  const double threshold = 1000 * options->dual_feasibility_tolerance;

  auto checkImpliedBound = [&](HighsInt row, HighsInt col, double val,
                               double dualRowBnd, double residualAct,
                               HighsInt direction) {
    if (direction * residualAct <= -kHighsInf) return;
    double impliedBound = static_cast<double>(
        (static_cast<HighsCDouble>(dualRowBnd) - residualAct) / val);

    if (std::abs(impliedBound) * kHighsTiny >
        options->dual_feasibility_tolerance)
      return;

    if (direction * val > 0) {
      // only tighten bound if it is tighter by a wide enough margin
      if (impliedBound < implRowDualUpper[row] - threshold)
        changeImplRowDualUpper(row, impliedBound, col);
    } else {
      if (impliedBound > implRowDualLower[row] + threshold)
        changeImplRowDualLower(row, impliedBound, col);
    }
  };

  if (dualRowUpper != kHighsInf)
    checkImpliedBound(
        row, col, val, dualRowUpper,
        impliedDualRowBounds.getResidualSumLowerOrig(col, row, val),
        HighsInt{1});

  if (dualRowLower != -kHighsInf)
    checkImpliedBound(
        row, col, val, dualRowLower,
        impliedDualRowBounds.getResidualSumUpperOrig(col, row, val),
        HighsInt{-1});
}

void HPresolve::updateRowDualImpliedBounds(HighsInt col) {
  // update dual implied bounds of all rows in given column
  assert(col >= 0 && col < model->num_col_);
  if (!checkUpdateRowDualImpliedBounds(col)) return;
  for (const HighsSliceNonzero& nonzero : getColumnVector(col))
    updateRowDualImpliedBounds(nonzero.index(), col, nonzero.value());
}

bool HPresolve::checkUpdateColImpliedBounds(HighsInt row, double* rowLower,
                                            double* rowUpper) const {
  // check if implied bounds of columns in given row can be updated (i.e. if
  // row's left-hand or right-hand side is finite and number of infinite
  // contributions to corresponding activity bounds is at most one)
  // Substituting the opposite row side here is the same DUAL reduction that
  // rowPresolve's implied-equation conversion performs, and it is unsound for
  // the same reason when complementarity is enforced by branching rather than
  // by the LP: isImpliedEquationAt{Lower,Upper} read implRowDual{Lower,Upper}
  // and conclude from complementary slackness of the RELAXATION that the row
  // is tight, which need not hold at the true optimum.  Gating it here leaves
  // the honest row bounds in place; callers then derive implied column bounds
  // only from sides the primal actually guarantees.
  // (exposure path + measurements: docs/internal/misc.md)
  const bool dual_implied_ok = !dualReductionsBanned();
  double myRowLower = (dual_implied_ok && isImpliedEquationAtUpper(row))
                          ? model->row_upper_[row]
                          : model->row_lower_[row];
  double myRowUpper = (dual_implied_ok && isImpliedEquationAtLower(row))
                          ? model->row_lower_[row]
                          : model->row_upper_[row];
  assert(myRowLower != kHighsInf);
  assert(myRowUpper != -kHighsInf);

  if (rowLower != nullptr) *rowLower = myRowLower;
  if (rowUpper != nullptr) *rowUpper = myRowUpper;

  return (myRowLower != -kHighsInf &&
          impliedRowBounds.getNumInfSumUpperOrig(row) <= 1) ||
         (myRowUpper != kHighsInf &&
          impliedRowBounds.getNumInfSumLowerOrig(row) <= 1);
}

HPresolve::Result HPresolve::updateColImpliedBounds(HighsInt row, HighsInt col,
                                                    double val) {
  // propagate implied column bound upper bound if row has an upper bound
  double rowLower, rowUpper;
  if (!checkUpdateColImpliedBounds(row, &rowLower, &rowUpper))
    return Result::kOk;

  const double threshold = 1000 * primal_feastol;

  auto checkImpliedBound = [&](HighsInt row, HighsInt col, double val,
                               double rowBnd, double residualAct,
                               HighsInt direction) {
    if (direction * residualAct <= -kHighsInf) return Result::kOk;
    double impliedBound = static_cast<double>(
        (static_cast<HighsCDouble>(rowBnd) - residualAct) / val);

    if (std::abs(impliedBound) * kHighsTiny > primal_feastol)
      return Result::kOk;

    // A temporary cut is removed at the end of restart presolve, so its
    // implied bound cannot be used to identify a column as implied free.
    const auto* stack =
        mipsolver ? &mipsolver->mipdata_->postSolveStack : nullptr;
    const bool useImplBound = !stack || !stack->isCutRow(row);
    // Implied-bound bookkeeping skips complementarity members. Keep the
    // explicit tightening from an appended model row for those members.
    const bool writeExplicitBound =
        !useImplBound ||
        (stack && isComplMember(col) &&
         stack->getOrigRowIndex(row) >= mipsolver->orig_model_->num_row_);

    if (direction * val > 0) {
      // upper bound
      // when solving a MIP, keep (1) tighter bounds on integer variables or (2)
      // implied bound (as column bound)
      bool updateColBound =
          mipsolver != nullptr &&
          ((model->integrality_[col] != HighsVarType::kContinuous &&
            impliedBound < model->col_upper_[col] - primal_feastol) ||
           (writeExplicitBound &&
            impliedBound < model->col_upper_[col] - threshold));

      // only tighten bound if it is tighter by a wide enough margin
      if (useImplBound && impliedBound < implColUpper[col] - threshold)
        changeImplColUpper(col, impliedBound, row);
      if (updateColBound)
        HPRESOLVE_CHECKED_CALL(changeColUpper(col, impliedBound));
    } else {
      // lower bound
      // when solving a MIP, keep (1) tighter bounds on integer variables or (2)
      // implied bound (as column bound)
      bool updateColBound =
          mipsolver != nullptr &&
          ((model->integrality_[col] != HighsVarType::kContinuous &&
            impliedBound > model->col_lower_[col] + primal_feastol) ||
           (writeExplicitBound &&
            impliedBound > model->col_lower_[col] + threshold));

      // only tighten bound if it is tighter by a wide enough margin
      if (useImplBound && impliedBound > implColLower[col] + threshold)
        changeImplColLower(col, impliedBound, row);
      if (updateColBound)
        HPRESOLVE_CHECKED_CALL(changeColLower(col, impliedBound));
    }
    return Result::kOk;
  };

  if (rowUpper != kHighsInf)
    HPRESOLVE_CHECKED_CALL(checkImpliedBound(
        row, col, val, rowUpper,
        impliedRowBounds.getResidualSumLowerOrig(row, col, val), HighsInt{1}));

  if (rowLower != -kHighsInf)
    HPRESOLVE_CHECKED_CALL(checkImpliedBound(
        row, col, val, rowLower,
        impliedRowBounds.getResidualSumUpperOrig(row, col, val), HighsInt{-1}));

  return Result::kOk;
}

HPresolve::Result HPresolve::updateColImpliedBounds(HighsInt row) {
  // update implied bounds of all columns in given row
  assert(row >= 0 && row < model->num_row_);
  if (!checkUpdateColImpliedBounds(row)) return Result::kOk;
  if (complTimingEnabled) {
    ++complTiming.nUpdColImplRows;
    complTiming.nUpdColImplNz += (int64_t)rowsize[row];
  }
  for (const HighsSliceNonzero& nonzero : getRowVector(row))
    HPRESOLVE_CHECKED_CALL(
        updateColImpliedBounds(row, nonzero.index(), nonzero.value()));
  return Result::kOk;
}

void HPresolve::resetColImpliedBounds(HighsInt col, HighsInt row) {
  assert(row == -1 || colLowerSource[col] == row || colUpperSource[col] == row);
  if (!colDeleted[col]) {
    // set implied bounds to infinite values if (1) they were deduced from the
    // given row or (2) no row was given
    if (colLowerSource[col] != -1 && (row == -1 || colLowerSource[col] == row))
      changeImplColLower(col, -kHighsInf, -1);
    if (colUpperSource[col] != -1 && (row == -1 || colUpperSource[col] == row))
      changeImplColUpper(col, kHighsInf, -1);
  } else if (row != -1 && !rowDeleted[row]) {
    // remove column from row-wise implied bound storage
    colImplSourceByRow[row].erase(col);
  }
}

void HPresolve::resetRowDualImpliedBoundsDerivedFromRowCols(HighsInt row) {
  // a row that gains a finite side loosens its dual bound from zero to
  // infinity; implied row dual bounds derived from the dual constraints of
  // the row's columns used the old dual bound and are reset
  for (const HighsSliceNonzero& nz : getRowVector(row))
    resetRowDualImpliedBoundsDerivedFromCol(nz.index());
}

void HPresolve::resetRowDualImpliedBounds(HighsInt row, HighsInt col) {
  assert(col == -1 || rowDualLowerSource[row] == col ||
         rowDualUpperSource[row] == col);
  if (!rowDeleted[row]) {
    // set implied bounds to infinite values if (1) they were deduced from the
    // given column or (2) no column was given
    if (rowDualLowerSource[row] != -1 &&
        (col == -1 || rowDualLowerSource[row] == col))
      changeImplRowDualLower(row, -kHighsInf, -1);
    if (rowDualUpperSource[row] != -1 &&
        (col == -1 || rowDualUpperSource[row] == col))
      changeImplRowDualUpper(row, kHighsInf, -1);
  } else if (col != -1 && !colDeleted[col]) {
    // remove row from column-wise implied bound storage
    implRowDualSourceByCol[col].erase(row);
  }
}

void HPresolve::resetColImpliedBoundsDerivedFromRow(HighsInt row) {
  // reset implied column bounds affected by a modification in a row
  // (removed / added non-zeros, etc.)
  if (colImplSourceByRow[row].empty()) return;
  std::set<HighsInt> affectedCols;
  affectedCols.swap(colImplSourceByRow[row]);
  for (const HighsInt& col : affectedCols) {
    // set implied bounds to infinite values if they were deduced from the
    // given row
    resetColImpliedBounds(col, row);
  }
}

void HPresolve::resetRowDualImpliedBoundsDerivedFromCol(HighsInt col) {
  // reset implied row dual bounds affected by a modification in a column
  // (removed / added non-zeros, etc.)
  if (implRowDualSourceByCol[col].empty()) return;
  std::set<HighsInt> affectedRows;
  affectedRows.swap(implRowDualSourceByCol[col]);
  for (const HighsInt& row : affectedRows) {
    // set implied bounds to infinite values if they were deduced from the
    // given column
    resetRowDualImpliedBounds(row, col);
  }
}

void HPresolve::resetRowDualImpliedBoundsIfDualSideLost(HighsInt col,
                                                        bool isLowerBound) {
  // while the column's lower (upper) bound is strictly implied, the dual
  // constraint of the column has the side sum_i a_ij y_i >= (<=) c_j, which
  // yields lower (upper) bounds on y_i for positive coefficients and upper
  // (lower) bounds for negative coefficients. the side >= (<=) is lost when
  // the lower (upper) bound is no longer strictly implied, i.e. when it is
  // tightened such that it may become active, or when the implied lower (upper)
  // bound from the rows is relaxed. then the implied row dual bounds derived
  // from the lost side are reset.
  if (isStrictlyImpliedForDual(col, isLowerBound)) return;
  if (implRowDualSourceByCol[col].empty()) return;
  // walk the column rather than implRowDualSourceByCol[col], since the sign of
  // the coefficient is needed and looking it up with findNonzero would splay
  // the row, which invalidates a traversal of the row by a caller
  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    HighsInt row = nonzero.index();
    if ((nonzero.value() > 0) == isLowerBound) {
      if (rowDualLowerSource[row] == col)
        changeImplRowDualLower(row, -kHighsInf, -1);
    } else {
      if (rowDualUpperSource[row] == col)
        changeImplRowDualUpper(row, kHighsInf, -1);
    }
  }
}

HighsInt HPresolve::findNonzero(HighsInt row, HighsInt col) {
  if (complTimingEnabled) ++complTiming.nFindNonzero;
  if (rowroot[row] == -1) return -1;

  auto get_row_left = [&](HighsInt pos) -> HighsInt& { return ARleft[pos]; };
  auto get_row_right = [&](HighsInt pos) -> HighsInt& { return ARright[pos]; };
  auto get_row_key = [&](HighsInt pos) { return Acol[pos]; };
  rowroot[row] =
      highs_splay(col, rowroot[row], get_row_left, get_row_right, get_row_key);

  if (Acol[rowroot[row]] == col) return rowroot[row];

  return -1;
}

HPresolve::Result HPresolve::shrinkProblem(
    HighsPostsolveStack& postsolve_stack) {
  // Release resolved pairs before compressing indices, so that surviving
  // partners of resolved pairs do not stay flagged as members.  This must be
  // the COMMITTING release, not the flags-only drop: a member can be fixed
  // strictly positive by a generic reduction outside fastPresolveLoop (e.g.
  // a forcing row firing during detectParallelRowsAndCols), and dropping
  // that half-decided pair without forcing the partner to zero silently
  // relaxes the model.  Any entry left in complColFixValue afterwards
  // belongs to a pair whose column is deleted, so the map can be cleared.
  if (hasComplementarity())
    HPRESOLVE_CHECKED_CALL(releaseResolvedComplementarityPairs());
  complColFixValue.clear();

  complC5InvalidateMemo();
  HighsInt oldNumCol = model->num_col_;
  model->num_col_ = 0;
  std::vector<HighsInt> newColIndex(oldNumCol);
  const bool have_col_names = model->col_names_.size() > 0;
  assert(!have_col_names ||
         model->col_names_.size() == static_cast<size_t>(oldNumCol));
  for (HighsInt i = 0; i != oldNumCol; ++i) {
    if (colDeleted[i])
      newColIndex[i] = -1;
    else {
      newColIndex[i] = model->num_col_++;
      if (newColIndex[i] < i) {
        model->col_cost_[newColIndex[i]] = model->col_cost_[i];
        model->col_lower_[newColIndex[i]] = model->col_lower_[i];
        model->col_upper_[newColIndex[i]] = model->col_upper_[i];
        assert(!std::isnan(model->col_lower_[newColIndex[i]]));
        assert(!std::isnan(model->col_upper_[newColIndex[i]]));
        model->integrality_[newColIndex[i]] = model->integrality_[i];
        implColLower[newColIndex[i]] = implColLower[i];
        implColUpper[newColIndex[i]] = implColUpper[i];
        colLowerSource[newColIndex[i]] = colLowerSource[i];
        colUpperSource[newColIndex[i]] = colUpperSource[i];
        implRowDualSourceByCol[newColIndex[i]] = implRowDualSourceByCol[i];
        colhead[newColIndex[i]] = colhead[i];
        colsize[newColIndex[i]] = colsize[i];
        if (have_col_names)
          model->col_names_[newColIndex[i]] = std::move(model->col_names_[i]);
        changedColFlag[newColIndex[i]] = changedColFlag[i];
        if (!colComplMember.empty())
          colComplMember[newColIndex[i]] = colComplMember[i];
        if (!colBoundPairPrimal.empty())
          colBoundPairPrimal[newColIndex[i]] = colBoundPairPrimal[i];
      }
    }
  }
  colDeleted.assign(model->num_col_, false);
  model->col_cost_.resize(model->num_col_);
  model->col_lower_.resize(model->num_col_);
  model->col_upper_.resize(model->num_col_);
  model->integrality_.resize(model->num_col_);
  implColLower.resize(model->num_col_);
  implColUpper.resize(model->num_col_);
  colLowerSource.resize(model->num_col_);
  colUpperSource.resize(model->num_col_);
  implRowDualSourceByCol.resize(model->num_col_);
  colhead.resize(model->num_col_);
  colsize.resize(model->num_col_);
  if (have_col_names) model->col_names_.resize(model->num_col_);
  changedColFlag.resize(model->num_col_);
  if (!colComplMember.empty()) colComplMember.resize(model->num_col_);
  if (!colBoundPairPrimal.empty())
    colBoundPairPrimal.resize(model->num_col_);
  numDeletedCols = 0;
  HighsInt oldNumRow = model->num_row_;
  const bool have_row_names = model->row_names_.size() > 0;
  assert(!have_row_names ||
         model->row_names_.size() == static_cast<size_t>(oldNumRow));
  model->num_row_ = 0;
  std::vector<HighsInt> newRowIndex(oldNumRow);
  for (HighsInt i = 0; i != oldNumRow; ++i) {
    if (rowDeleted[i])
      newRowIndex[i] = -1;
    else {
      newRowIndex[i] = model->num_row_++;
      if (newRowIndex[i] < i) {
        model->row_lower_[newRowIndex[i]] = model->row_lower_[i];
        model->row_upper_[newRowIndex[i]] = model->row_upper_[i];
        assert(!std::isnan(model->row_lower_[newRowIndex[i]]));
        assert(!std::isnan(model->row_upper_[newRowIndex[i]]));
        rowDualLower[newRowIndex[i]] = rowDualLower[i];
        rowDualUpper[newRowIndex[i]] = rowDualUpper[i];
        implRowDualLower[newRowIndex[i]] = implRowDualLower[i];
        implRowDualUpper[newRowIndex[i]] = implRowDualUpper[i];
        rowDualLowerSource[newRowIndex[i]] = rowDualLowerSource[i];
        rowDualUpperSource[newRowIndex[i]] = rowDualUpperSource[i];
        colImplSourceByRow[newRowIndex[i]] = colImplSourceByRow[i];
        rowroot[newRowIndex[i]] = rowroot[i];
        rowsize[newRowIndex[i]] = rowsize[i];
        rowsizeInteger[newRowIndex[i]] = rowsizeInteger[i];
        rowsizeImplInt[newRowIndex[i]] = rowsizeImplInt[i];
        if (have_row_names)
          model->row_names_[newRowIndex[i]] = std::move(model->row_names_[i]);
        changedRowFlag[newRowIndex[i]] = changedRowFlag[i];
        if (!rowComplMember.empty()) {
          rowComplMember[newRowIndex[i]] = rowComplMember[i];
          rowComplDual[newRowIndex[i]] = rowComplDual[i];
        }
        singleEquationChecked[newRowIndex[i]] = singleEquationChecked[i];
      }
    }
  }
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (colLowerSource[i] != -1)
      colLowerSource[i] = newRowIndex[colLowerSource[i]];
    if (colUpperSource[i] != -1)
      colUpperSource[i] = newRowIndex[colUpperSource[i]];
  }

  for (HighsInt i = 0; i != model->num_row_; ++i) {
    if (rowDualLowerSource[i] != -1)
      rowDualLowerSource[i] = newColIndex[rowDualLowerSource[i]];
    if (rowDualUpperSource[i] != -1)
      rowDualUpperSource[i] = newColIndex[rowDualUpperSource[i]];
    // rowComplDual holds a *column* index (the pair's dual col); remap its value
    if (!rowComplMember.empty() && rowComplDual[i] != -1)
      rowComplDual[i] = newColIndex[rowComplDual[i]];
  }

  for (HighsInt i = 0; i != model->num_col_; ++i) {
    std::set<HighsInt> newSet;
    std::for_each(implRowDualSourceByCol[i].cbegin(),
                  implRowDualSourceByCol[i].cend(), [&](const HighsInt& row) {
                    if (newRowIndex[row] != -1)
                      newSet.emplace(newRowIndex[row]);
                  });
    implRowDualSourceByCol[i] = std::move(newSet);
  }

  for (HighsInt i = 0; i != model->num_row_; ++i) {
    std::set<HighsInt> newSet;
    std::for_each(colImplSourceByRow[i].cbegin(), colImplSourceByRow[i].cend(),
                  [&](const HighsInt& col) {
                    if (newColIndex[col] != -1)
                      newSet.emplace(newColIndex[col]);
                  });
    colImplSourceByRow[i] = std::move(newSet);
  }
  rowDeleted.assign(model->num_row_, false);
  model->row_lower_.resize(model->num_row_);
  model->row_upper_.resize(model->num_row_);
  rowDualLower.resize(model->num_row_);
  rowDualUpper.resize(model->num_row_);
  implRowDualLower.resize(model->num_row_);
  implRowDualUpper.resize(model->num_row_);
  rowDualLowerSource.resize(model->num_row_);
  rowDualUpperSource.resize(model->num_row_);
  colImplSourceByRow.resize(model->num_row_);
  rowroot.resize(model->num_row_);
  rowsize.resize(model->num_row_);
  rowsizeInteger.resize(model->num_row_);
  rowsizeImplInt.resize(model->num_row_);
  if (have_row_names) model->row_names_.resize(model->num_row_);
  changedRowFlag.resize(model->num_row_);
  if (!rowComplMember.empty()) {
    rowComplMember.resize(model->num_row_);
    rowComplDual.resize(model->num_row_);
  }
  singleEquationChecked.resize(model->num_row_);

  numDeletedRows = 0;
  postsolve_stack.compressIndexMaps(newRowIndex, newColIndex);
  impliedRowBounds.shrink(newRowIndex, model->num_row_);
  impliedDualRowBounds.shrink(newColIndex, model->num_col_);

  for (size_t i = 0; i != Avalue.size(); ++i) {
    if (Avalue[i] == 0) continue;
    assert(newColIndex[Acol[i]] != -1);
    assert(newRowIndex[Arow[i]] != -1);
    Acol[i] = newColIndex[Acol[i]];
    Arow[i] = newRowIndex[Arow[i]];
  }

  // update index sets
  for (HighsInt& singCol : singletonColumns) singCol = newColIndex[singCol];
  singletonColumns.erase(
      std::remove(singletonColumns.begin(), singletonColumns.end(), -1),
      singletonColumns.end());

  for (HighsInt& chgCol : changedColIndices) chgCol = newColIndex[chgCol];
  changedColIndices.erase(
      std::remove(changedColIndices.begin(), changedColIndices.end(), -1),
      changedColIndices.end());

  for (HighsInt& singRow : singletonRows) singRow = newRowIndex[singRow];
  singletonRows.erase(
      std::remove(singletonRows.begin(), singletonRows.end(), -1),
      singletonRows.end());

  for (HighsInt& chgRow : changedRowIndices) chgRow = newRowIndex[chgRow];
  changedRowIndices.erase(
      std::remove(changedRowIndices.begin(), changedRowIndices.end(), -1),
      changedRowIndices.end());

  for (auto& rowColPair : substitutionOpportunities) {
    // skip deleted elements
    if (rowColPair.first == -1) continue;
    rowColPair.first = newRowIndex[rowColPair.first];
    rowColPair.second = newColIndex[rowColPair.second];
  }
  substitutionOpportunities.erase(
      std::remove_if(substitutionOpportunities.begin(),
                     substitutionOpportunities.end(),
                     [&](const std::pair<HighsInt, HighsInt>& p) {
                       return p.first == -1 || p.second == -1;
                     }),
      substitutionOpportunities.end());

  // todo remove equation set and replace with a vector of doubleton eqs
  // Row indices change here, so any queued re-key refers to the old space.
  pendingEqReinsert.clear();
  equations.clear();
  eqiters.assign(model->num_row_, equations.end());
  eqReinsertPending.assign(model->num_row_, 0);
  pendingEqKey.assign(model->num_row_, 0);
  for (HighsInt i = 0; i != model->num_row_; ++i) {
    if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
  }

  // Remap the complementarity pair vectors to the shrunk indices so that
  // complementarityBoundTighten (which iterates them during presolve) keeps
  // referring to the correct columns/rows. A pair whose member was removed is
  // dropped (its complementarity is trivially satisfied). The final
  // presolved-model pairs are rebuilt from the original model in
  // remapComplementarityPairs, so this only needs to keep in-presolve state
  // consistent.
  if (!model->bilevel_.pairs.empty()) {
    std::vector<HighsLp::HighsComplementarityPair> remapped;
    remapped.reserve(model->bilevel_.pairs.size());
    for (const auto& pair : model->bilevel_.pairs) {
      const HighsInt ns = newColIndex[pair.first];
      const HighsInt nl = newColIndex[pair.second];
      // carry at_upper/bound_val: the bound side and reference bound are
      // properties of the pair, not of the index space
      if (ns != -1 && nl != -1) {
        remapped.push_back({ns, nl, pair.at_upper, pair.bound_val});
      } else {
        // Every RESOLVED pair was already removed by the committing release
        // above, so a pair still here whose member vanished was deleted
        // WITHOUT a resolution -- the complementarity constraint is gone and
        // the model is relaxed.  Say so, with the same wording as the
        // row-pair release in dropResolvedComplementarityPairs; dropping it
        // in silence is how a substitution or duplicate-column merge that
        // bypassed removeFixedCol turns into a wrong "proven optimal".
        // kError, not kWarning, matching the removed-unresolved verdict in
        // dropResolvedComplementarityPairs: this release genuinely relaxes
        // the model.  (highsLogUser gates the two levels identically, so
        // this buys the greppable prefix and the "defect, not note" reading,
        // not different filtering.)
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity column pair (primal col %d, dual col "
                     "%d) released because a member was deleted without a "
                     "recorded resolution; model may be relaxed\n",
                     (int)pair.first, (int)pair.second);
      }
    }
    model->bilevel_.pairs = std::move(remapped);
  }
  if (!model->bilevel_.row_pairs.empty()) {
    std::vector<HighsLp::HighsComplementarityRowPair> remapped;
    remapped.reserve(model->bilevel_.row_pairs.size());
    for (const auto& pair : model->bilevel_.row_pairs) {
      const HighsInt nr = newRowIndex[pair.first];
      const HighsInt nl = newColIndex[pair.second];
      // carry at_upper/bound_val: the side is a property of the pair, not of
      // the index space (bound_val may be stale in-presolve -- see the
      // struct's docs -- and is re-synced on presolve exit)
      if (nr != -1 && nl != -1) {
        remapped.push_back({nr, nl, pair.at_upper, pair.bound_val});
      } else {
        // Same argument as the column-pair loop above, kError included.
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity row pair (row %d, dual col %d) released "
                     "because a member was deleted without a recorded "
                     "resolution; model may be relaxed\n",
                     (int)pair.first, (int)pair.second);
      }
    }
    model->bilevel_.row_pairs = std::move(remapped);
  }
  if (mipsolver != nullptr) {
    mipsolver->mipdata_->rowMatrixSet = false;
    mipsolver->mipdata_->objectiveFunction = HighsObjectiveFunction(*mipsolver);
    mipsolver->mipdata_->getDomain() = HighsDomain(*mipsolver);
    mipsolver->mipdata_->cliquetable.rebuild(model->num_col_, postsolve_stack,
                                             mipsolver->mipdata_->getDomain(),
                                             newColIndex, newRowIndex);
    mipsolver->mipdata_->implications.rebuild(model->num_col_, newColIndex,
                                              newRowIndex);
    mipsolver->mipdata_->getCutPool() =
        HighsCutPool(mipsolver->model_->num_col_,
                     mipsolver->options_mip_->mip_pool_age_limit,
                     mipsolver->options_mip_->mip_pool_soft_limit, 0);
    mipsolver->mipdata_->getConflictPool() =
        HighsConflictPool(5 * mipsolver->options_mip_->mip_pool_age_limit,
                          mipsolver->options_mip_->mip_pool_soft_limit);

    for (HighsInt i = 0; i != oldNumCol; ++i)
      if (newColIndex[i] != -1) numProbes[newColIndex[i]] = numProbes[i];

    mipsolver->mipdata_->debugSolution.shrink(newColIndex);
    numProbes.resize(model->num_col_);
    // Need to set the constraint matrix dimensions
    model->setMatrixDimensions();
  }
  // The deleted-row verdicts are keyed by OLD row indices; the pairs they
  // belonged to were released/dropped above, so clear rather than remap --
  // stale entries would alias new rows and mis-key the "model may be
  // relaxed" diagnostic in dropResolvedComplementarityPairs.
  complRowDeletedResolved.clear();
  // Need to set the constraint matrix dimensions
  model->setMatrixDimensions();
  // Need to reset current number of deleted rows and columns in logging
  analysis_.resetNumDeleted();
  return Result::kOk;
}

HPresolve::Result HPresolve::dominatedColumns(
    HighsPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.mipPassesT);
  // Normally always-on, but switchable via presolve_rule_off +
  // presolve_rule_off_allow_all: domination fixes columns using the objective,
  // and even at equal (zero) cost the structural side can still fire, so it is
  // objective-dependent and unsound for a reduced model re-solved with a
  // changing objective.
  if (!analysis_.allow_rule_[kPresolveRuleDominatedCol]) return Result::kOk;
  // Dual reduction: unsound when complementarity is enforced outside the LP
  // (see hasComplementarity()). Domination fixes columns from the (leader)
  // objective / column duals, which do not govern the follower/dual columns.
  // Also off under the capacity guard (see capacityGuard()).
  if (dualReductionsBanned()) return Result::kOk;
  // See section 6.4 "Dominated columns", Achterberg et al., Presolve Reductions
  // in Mixed Integer Programming, INFORMS Journal on Computing 32(2):473-506.
  // See also Gamrath, G., Koch, T., Martin, A. et al., Progress in presolving
  // for mixed integer programming, Math. Prog. Comp. 7, 367–398 (2015).
  //
  // Given a domination relationship x_j ≻ x_k (Definition 1 in Gamrath
  // et al.), there exists an optimal solution where x_j = u_j or x_k = l_k
  // (Theorem 2). If this can be verified (e.g. via implied bounds or
  // cliques), the dominated variable is fixed. Otherwise, predictive bound
  // analysis (Theorem 3) derives tighter bounds on x_j and x_k by computing
  // implied bounds conditional on the other variable being at its extreme.
  // Worst-case bounds (MINU/MAXU) use the worst-case row activity (maximal
  // for ≤-constraints, minimal for ≥-constraints) to obtain bounds that are
  // feasible independent of other variables' values.

  // non-zero signatures for comparing columns
  std::vector<std::pair<uint32_t, uint32_t>> signatures(model->num_col_);

  // count overall number of domination checks and number of checks performed
  // for predictive bound analysis
  size_t numDomChecks = 0;
  size_t numDomChecksPredBndAnalysis = 0;

  auto isBinary = [&](HighsInt i) {
    return model->integrality_[i] == HighsVarType::kInteger &&
           model->col_lower_[i] == 0.0 && model->col_upper_[i] == 1.0;
  };

  auto addSignature = [&](HighsInt row, HighsInt col, uint32_t rowLowerFinite,
                          uint32_t rowUpperFinite) {
    HighsInt rowHashedPos = (HighsHashHelpers::hash(row) >> 59);
    assert(rowHashedPos < 32);
    signatures[col].first |= rowLowerFinite << rowHashedPos;
    signatures[col].second |= rowUpperFinite << rowHashedPos;
  };

  auto checkDominationNonZero = [&](HighsInt row, double aj, double ak) {
    if (isRanged(row)) {
      // the row is an equality or ranged row, therefore the coefficients must
      // be parallel, otherwise one of the inequalities given by the row rules
      // out domination
      if (std::abs(aj - ak) > options->small_matrix_value) return false;
      return true;
    }

    // normalize row to a <= constraint
    if (model->row_upper_[row] == kHighsInf) {
      aj = -aj;
      ak = -ak;
    }

    // the coefficient of the dominating column needs to be smaller than or
    // equal to the coefficient of the dominated column
    if (aj > ak + options->small_matrix_value) return false;
    return true;
  };

  auto checkDomination = [&](HighsInt scalj, HighsInt j, HighsInt scalk,
                             HighsInt k) {
    // increment counter
    numDomChecks++;

    // rule out domination from integers to continuous variables
    if (model->integrality_[j] == HighsVarType::kInteger &&
        model->integrality_[k] == HighsVarType::kContinuous)
      return false;

    // check the signatures
    uint32_t sjMinus = signatures[j].first;
    uint32_t sjPlus = signatures[j].second;
    if (scalj == -1) std::swap(sjPlus, sjMinus);

    uint32_t skMinus = signatures[k].first;
    uint32_t skPlus = signatures[k].second;
    if (scalk == -1) std::swap(skPlus, skMinus);

    // the set of rows with a negative coefficient must be a superset of the
    // dominated columns set of rows with a negative coefficient
    if ((~sjMinus & skMinus) != 0) return false;

    // the set of rows with a positive coefficient must be a subset of the
    // dominated columns set of rows with a positive coefficient
    if ((sjPlus & ~skPlus) != 0) return false;

    // the dominating columns cost must be smaller or equal to the dominated
    // columns cost
    if (scalj * model->col_cost_[j] >
        scalk * model->col_cost_[k] + options->small_matrix_value)
      return false;

    // finally check the column vectors
    for (const HighsSliceNonzero& nonz : getColumnVector(j)) {
      HighsInt row = nonz.index();
      HighsInt akPos = findNonzero(row, k);
      if (!checkDominationNonZero(row, scalj * nonz.value(),
                                  scalk * (akPos == -1 ? 0.0 : Avalue[akPos])))
        return false;
    }

    // check row only occurring in the column vector of k
    for (const HighsSliceNonzero& nonz : getColumnVector(k)) {
      HighsInt row = nonz.index();
      HighsInt ajPos = findNonzero(row, j);
      // only rows in which aj does not occur are left to check
      if (ajPos != -1) continue;
      if (!checkDominationNonZero(row, 0.0, scalk * nonz.value())) return false;
    }

    return true;
  };

  for (size_t i = 0; i != Avalue.size(); ++i) {
    if (Avalue[i] == 0) continue;

    HighsInt row = Arow[i];
    HighsInt col = Acol[i];
    bool rowLowerFinite = model->row_lower_[row] != -kHighsInf;
    bool rowUpperFinite = model->row_upper_[row] != kHighsInf;

    if (Avalue[i] > 0)
      addSignature(row, col, rowLowerFinite, rowUpperFinite);
    else
      addSignature(row, col, rowUpperFinite, rowLowerFinite);
  }

  // count number of fixed columns and modified bounds
  HighsInt numCols = 0;
  HighsInt numFixedCols = 0;
  HighsInt numFixedColsPredBndAnalysis = 0;
  HighsInt numModifiedBndsPredBndAnalysis = 0;

  // parameters for predictive bound analysis
  const size_t maxAverageNumDomChecksPredBndAnalysis = 10000;
  const double minAverageNumRedsPredBndAnalysis = 1e-2;

  // perform predictive bound analysis?
  bool allowPredBndAnalysis = true;
  std::vector<HighsInt> check_rowpositions;

  for (HighsInt j = 0; j < model->num_col_; ++j) {
    // skip deleted columns
    if (colDeleted[j]) continue;

    // increment counter for number of columns
    numCols++;

    // initialise
    HighsInt bestRowPlus = -1;
    HighsInt bestRowPlusLen = kHighsIInf;
    double ajBestRowPlus = 0.0;
    HighsInt bestRowMinus = -1;
    HighsInt bestRowMinusLen = kHighsIInf;
    double ajBestRowMinus = 0.0;

    for (const HighsSliceNonzero& nonz : getColumnVector(j)) {
      HighsInt row = nonz.index();
      HighsInt scale = model->row_upper_[row] != kHighsInf ? 1 : -1;

      double val = scale * nonz.value();
      if (val > 0.0 && rowsize[row] < bestRowPlusLen) {
        bestRowPlus = row;
        bestRowPlusLen = rowsize[row];
        ajBestRowPlus = nonz.value();
      }

      if (val < 0.0 && rowsize[row] < bestRowMinusLen) {
        bestRowMinus = row;
        bestRowMinusLen = rowsize[row];
        ajBestRowMinus = nonz.value();
      }
    }

    // lambda for fixing variables
    auto fixCol = [&](HighsInt col, HighsInt direction) {
      numFixedCols++;
      if (direction > 0) {
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
      } else {
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
      }
      // remove row singletons and doubleton equations
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
      HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
      return Result::kOk;
    };

    // Predictive bound analysis (Theorem 3 from Gamrath et al. 2015).
    // The paper defines x_j ≻ x_k (j dominates k). The code checks
    // (direction * x_col) ≻ (direction_k * x_otherCol):
    //   direction = +1, multiplier = +1: x_j =  x_col,      x_k =  x_otherCol
    //   direction = +1, multiplier = -1: x_j =  x_col,      x_k = -x_otherCol
    //   direction = -1, multiplier = +1: x_j =  x_otherCol, x_k =  x_col
    //   direction = -1, multiplier = -1: x_j = -x_col,      x_k =  x_otherCol
    // col is the column being tightened, otherCol is the conditioning
    // column (whose value otherColBound is substituted).
    // colIsAtUpper = true : col = x_j, apply (i)/(iii)/(v)
    // colIsAtUpper = false: col = x_k, apply (ii)/(iv)/(vi)
    // otherColCoeffPattern: +1 = same-sign, -1 = opposite-sign coefficient
    //                       filter (opposite signs from negated-column
    //                       domination)
    auto tightenBounds = [&](HighsInt col, double colBound, bool colIsAtUpper,
                             HighsInt otherCol, double otherColBound,
                             HighsInt otherColCoeffPattern) {
      // bound should be finite
      assert(std::abs(otherColBound) != kHighsInf);
      // return if variable is already fixed
      if (model->col_lower_[col] == model->col_upper_[col]) return Result::kOk;
      // initialise bounds
      double lowerBound = -kHighsInf;
      double upperBound = kHighsInf;
      if (colIsAtUpper) {
        // For negated-column domination the paper's x_k is negated,
        // so (i)/(iii)/(v) below correspond to (ii)/(iv)/(vi) in the
        // paper with negated bounds and cost.
        // (i) x_j <= MINL^k_j(otherColBound)
        upperBound = computeImpliedUpperBound(col, otherCol, otherColBound,
                                              otherColCoeffPattern);
        // (iii) x_j >= min{colBound, MAXL^k_j(otherColBound)}
        lowerBound = std::min(
            colBound, computeImpliedLowerBound(col, otherCol, otherColBound,
                                               otherColCoeffPattern));
        if (model->col_cost_[col] <= 0) {
          // (v) if c_j <= 0, then x_j >= min{colBound,
          //                                  MINU^k_j(otherColBound)}
          double worstCaseUpper = computeWorstCaseUpperBound(
              col, otherCol, otherColBound, otherColCoeffPattern);
          lowerBound = std::max(lowerBound, std::min(colBound, worstCaseUpper));
        }
      } else {
        // For negated-column domination the paper's x_j is negated,
        // so (ii)/(iv)/(vi) below correspond to (i)/(iii)/(v) in the
        // paper with negated bounds and cost.
        // (ii) x_k >= MAXL^j_k(otherColBound)
        lowerBound = computeImpliedLowerBound(col, otherCol, otherColBound,
                                              otherColCoeffPattern);
        // (iv) x_k <= max{colBound, MINL^j_k(otherColBound)}
        upperBound = std::max(
            colBound, computeImpliedUpperBound(col, otherCol, otherColBound,
                                               otherColCoeffPattern));
        if (model->col_cost_[col] >= 0) {
          // (vi) if c_k >= 0, then x_k <= max{colBound,
          //                                   MAXU^j_k(otherColBound)}
          double worstCaseLower = computeWorstCaseLowerBound(
              col, otherCol, otherColBound, otherColCoeffPattern);
          upperBound = std::min(upperBound, std::max(colBound, worstCaseLower));
        }
      }
      // update bounds
      if (lowerBound < kHighsInf &&
          lowerBound > model->col_lower_[col] + primal_feastol) {
        if (lowerBound == model->col_upper_[col]) {
          numFixedColsPredBndAnalysis++;
          return fixCol(col, HighsInt{1});
        } else if (model->integrality_[col] != HighsVarType::kContinuous) {
          numModifiedBndsPredBndAnalysis++;
          HPRESOLVE_CHECKED_CALL(changeColLower(col, lowerBound));
        }
      }
      if (upperBound > -kHighsInf &&
          upperBound < model->col_upper_[col] - primal_feastol) {
        if (upperBound == model->col_lower_[col]) {
          numFixedColsPredBndAnalysis++;
          return fixCol(col, HighsInt{-1});
        } else if (model->integrality_[col] != HighsVarType::kContinuous) {
          numModifiedBndsPredBndAnalysis++;
          HPRESOLVE_CHECKED_CALL(changeColUpper(col, upperBound));
        }
      }
      return Result::kOk;
    };

    // lambda for checking whether two variables have the same type
    auto varsHaveSameType = [&](HighsInt col1, HighsInt col2) {
      return ((model->integrality_[col1] != HighsVarType::kContinuous &&
               model->integrality_[col2] != HighsVarType::kContinuous) ||
              (model->integrality_[col1] != HighsVarType::kInteger &&
               model->integrality_[col2] != HighsVarType::kInteger));
    };

    // lambda for (1) checking whether one of the two columns is dominated by
    // the other one and (2) fixing variables or strengthening bounds
    auto checkCols = [&](HighsInt row, HighsInt col, HighsInt k,
                         HighsInt direction, HighsInt multiplier,
                         bool boundImplied, bool hasCliques, bool sameVarType) {
      // compute direction for dominated variable
      // (1: lower bound; -1: upper bound)
      HighsInt direction_k = multiplier * direction;
      // get bounds
      double dominatingBound =
          direction > 0 ? model->col_upper_[col] : model->col_lower_[col];
      double dominatedBound =
          direction_k > 0 ? model->col_lower_[k] : model->col_upper_[k];
      // check if bounds are finite
      bool isDominatingBoundFinite = direction * dominatingBound != kHighsInf;
      bool isDominatedBoundFinite = direction_k * dominatedBound != -kHighsInf;
      // check whether variable 'k' can potentially be fixed. check if there are
      // cliques in advance instead of directly searching for a common clique.
      bool tryToFix = isDominatedBoundFinite && (boundImplied || hasCliques);
      // check whether predictive bound analysis can be performed. both
      // variables need to have the same type.
      bool tryToStrengthenBounds =
          (isDominatingBoundFinite || isDominatedBoundFinite) && sameVarType;
      if (tryToFix || tryToStrengthenBounds) {
        // increment counter for number of domination checks due to predictive
        // bound analysis
        if (!tryToFix) numDomChecksPredBndAnalysis++;
        // check for domination
        if (checkDomination(direction, col, direction_k, k)) {
          // Re-check the implied bound condition since earlier fixings in
          // this dominatedColumns call may have changed the model state
          bool currentBoundImplied =
              direction > 0 ? isUpperImplied(col) : isLowerImplied(col);
          if (tryToFix &&
              (currentBoundImplied ||
               mipsolver->mipdata_->cliquetable.haveCommonClique(
                   HighsCliqueTable::CliqueVar(col, direction > 0 ? 1 : 0),
                   HighsCliqueTable::CliqueVar(k, direction_k > 0 ? 1 : 0)))) {
            // direction =  1, multiplier =  1:
            // case (i)   ub(x_j) =  inf,  x_j >  x_k: set x_k = lb(x_k)
            // direction =  1, multiplier = -1:
            // case (ii)  ub(x_j) =  inf,  x_j > -x_k: set x_k = ub(x_k)
            // direction = -1, multiplier =  1:
            // case (iii) lb(x_j) = -inf, -x_j > -x_k: set x_k = ub(x_k)
            // direction = -1, multiplier = -1:
            // case (iv)  lb(x_j) = -inf, -x_j >  x_k: set x_k = lb(x_k)
            HPRESOLVE_CHECKED_CALL(fixCol(k, -direction_k));
          } else if (tryToStrengthenBounds) {
            // tighten bounds via predictive bound analysis, see Theorem 3
            // from Gamrath et al.'s paper
            if (isDominatedBoundFinite)
              HPRESOLVE_CHECKED_CALL(
                  tightenBounds(col, dominatingBound, direction > 0, k,
                                dominatedBound, direction * direction_k));
            if (!colDeleted[col] && isDominatingBoundFinite)
              HPRESOLVE_CHECKED_CALL(
                  tightenBounds(k, dominatedBound, direction_k < 0, col,
                                dominatingBound, direction * direction_k));
          }
        }
      }
      return Result::kOk;
    };

    // lambda for finding a domination relationship in the given row
    auto checkRow = [&](HighsInt row, HighsInt col, HighsInt direction,
                        double bestVal, bool boundImplied, bool hasCliques) {
      // the reductions below can store other rows and change this one, so
      // the row's nonzero positions are kept in a buffer of this loop, and a
      // position is checked to still hold a nonzero of the row before use
      if (rowDeleted[row]) return Result::kOk;
      getRowPositions(row, check_rowpositions);
      bool onlyPredBndAnalysis = !boundImplied && !hasCliques;
      for (HighsInt pos : check_rowpositions) {
        if (Avalue[pos] == 0.0 || Arow[pos] != row) continue;

        // get column index
        HighsInt k = Acol[pos];

        // skip column 'col' and deleted columns
        if (k == col || colDeleted[k]) continue;

        // get coefficient
        double ak = Avalue[pos];

        // check if variables have the same type
        bool sameVarType = varsHaveSameType(col, k);

        // skip checks if nothing to do
        if (onlyPredBndAnalysis && !sameVarType) continue;

        // try to fix variables or strengthen bounds
        // check already known non-zeros in respective columns in advance to
        // avoid (potentially slow) element-wise comparison if possible.
        if (checkDominationNonZero(row, direction * bestVal, direction * ak)) {
          HPRESOLVE_CHECKED_CALL(checkCols(row, col, k, direction, HighsInt{1},
                                           boundImplied, hasCliques,
                                           sameVarType));
          if (colDeleted[col] || rowDeleted[row]) break;
        }

        if (!colDeleted[k] && Avalue[pos] != 0.0 && Arow[pos] == row &&
            checkDominationNonZero(row, direction * bestVal, -direction * ak)) {
          HPRESOLVE_CHECKED_CALL(checkCols(row, col, k, direction, HighsInt{-1},
                                           boundImplied, hasCliques,
                                           sameVarType));
          if (colDeleted[col] || rowDeleted[row]) break;
        }
      }
      return Result::kOk;
    };

    // check if bounds are implied or there are cliques
    bool lowerImplied = isLowerImplied(j);
    bool upperImplied = isUpperImplied(j);
    bool hasNegCliques =
        isBinary(j) && mipsolver->mipdata_->cliquetable.numCliques(j, 0) > 0;
    bool hasPosCliques =
        isBinary(j) && mipsolver->mipdata_->cliquetable.numCliques(j, 1) > 0;

    // use row 'bestRowMinus'
    if (bestRowMinus != -1 &&
        (allowPredBndAnalysis || lowerImplied || hasNegCliques))
      HPRESOLVE_CHECKED_CALL(checkRow(bestRowMinus, j, HighsInt{-1},
                                      ajBestRowMinus, lowerImplied,
                                      hasNegCliques));

    // use row 'bestRowPlus'
    if (!colDeleted[j] && bestRowPlus != -1 &&
        (allowPredBndAnalysis || upperImplied || hasPosCliques))
      HPRESOLVE_CHECKED_CALL(checkRow(bestRowPlus, j, HighsInt{1},
                                      ajBestRowPlus, upperImplied,
                                      hasPosCliques));

    // do not use predictive bound analysis if it requires many domination
    // checks and only yields few fixings or improved bounds on average
    size_t averageNumDomChecksPredBndAnalysis =
        numDomChecksPredBndAnalysis / static_cast<size_t>(numCols);
    double averageNumRedsPredBndAnalysis =
        (numFixedColsPredBndAnalysis + numModifiedBndsPredBndAnalysis) /
        static_cast<double>(numCols);
    allowPredBndAnalysis =
        allowPredBndAnalysis &&
        (numDomChecksPredBndAnalysis <=
             30 * maxAverageNumDomChecksPredBndAnalysis ||
         (averageNumDomChecksPredBndAnalysis <=
              maxAverageNumDomChecksPredBndAnalysis &&
          averageNumRedsPredBndAnalysis >= minAverageNumRedsPredBndAnalysis));
  }

  if (numFixedCols > 0 || numModifiedBndsPredBndAnalysis > 0)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Fixed %d dominated columns and strengthened %d bounds\n",
                static_cast<int>(numFixedCols),
                static_cast<int>(numModifiedBndsPredBndAnalysis));

  return Result::kOk;
}

HPresolve::Result HPresolve::prepareProbing(
    HighsPostsolveStack& postsolve_stack, bool& firstCall) {
  HighsDomain& domain = mipsolver->mipdata_->getDomain();
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));

  toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
        model->a_matrix_.start_);
  okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
            model->a_matrix_.start_);

  cliquetable.setMaxEntries(numNonzeros());

  // first tighten all bounds if they have an implied bound that is tighter
  // than their column bound before probing this is not done for continuous
  // columns since it may allow stronger dual presolve and more aggregations
  double hugeBound = primal_feastol / kHighsTiny;
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (std::abs(implColLower[i]) <= hugeBound &&
        implColLower[i] > model->col_lower_[i])
      HPRESOLVE_CHECKED_CALL(changeColLower(i, implColLower[i]));

    if (std::abs(implColUpper[i]) <= hugeBound &&
        implColUpper[i] < model->col_upper_[i])
      HPRESOLVE_CHECKED_CALL(changeColUpper(i, implColUpper[i]));
  }

  // prepare for domain propagation
  mipsolver->mipdata_->setupDomainPropagation();

  // first call?
  firstCall = !mipsolver->mipdata_->cliquesExtracted;

  domain.propagate();
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  // extract cliques that are part of the formulation every time before probing
  // after the first call we only add cliques that directly correspond to set
  // packing constraints so that the clique merging step can extend/delete them
  if (firstCall) {
    mipsolver->mipdata_->cliquesExtracted = true;

    cliquetable.extractCliques(*mipsolver);
    if (domain.infeasible()) return Result::kPrimalInfeasible;

    // during presolve we keep the objective upper bound without the current
    // offset so we need to update it

    if (mipsolver->mipdata_->upper_limit != kHighsInf) {
      double tmpLimit = mipsolver->mipdata_->upper_limit;
      mipsolver->mipdata_->upper_limit = tmpLimit - model->offset_;
      cliquetable.extractObjCliques(*mipsolver);
      mipsolver->mipdata_->upper_limit = tmpLimit;
      if (domain.infeasible()) return Result::kPrimalInfeasible;
    }

    domain.propagate();
    if (domain.infeasible()) return Result::kPrimalInfeasible;
  }

  cliquetable.cleanupFixed(domain);
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  return Result::kOk;
}

HPresolve::Result HPresolve::finaliseProbing(
    HighsPostsolveStack& postsolve_stack, bool firstCall,
    HighsInt& numVarsFixed, HighsInt& numBndsTightened,
    HighsInt& numVarsSubstituted, HighsInt& liftedNonZeros) {
  HighsDomain& domain = mipsolver->mipdata_->getDomain();
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  cliquetable.cleanupFixed(domain);

  if (!firstCall) cliquetable.extractCliques(*mipsolver, false);
  cliquetable.runCliqueMerging(domain);

  // apply changes from probing

  // first delete redundant clique inequalities
  for (HighsInt delrow : cliquetable.getDeletedRows()) {
    if (rowDeleted[delrow]) continue;
    // Same guard, and the same reasoning, as checkRowRedundant: a
    // complementarity row deleted while its dual still roams free is dropped
    // in remapComplementarityPairs and the model is RELAXED.  "Redundant as a
    // clique inequality" says nothing about the pair -- the row also carries
    // the slack that the complementarity condition is stated over.  Deleting
    // is safe only when the dual is already pinned at zero.
    if (complDeletionRelaxesModel(delrow)) continue;
    removeRow(delrow);
  }
  cliquetable.getDeletedRows().clear();

  // add nonzeros from clique lifting before removing fixed variables, since
  // this might lead to stronger constraint sides
  auto& extensionvars = cliquetable.getCliqueExtensions();
  liftedNonZeros += static_cast<HighsInt>(extensionvars.size());
  for (const auto& cliqueextension : extensionvars) {
    if (rowDeleted[cliqueextension.first]) {
      --liftedNonZeros;
      continue;
    }
    // Never lift into a complementarity row.  Lifting rewrites the row's
    // slack function (and, on the val == 0 branch below, shifts both sides),
    // so the residual the pair's complementarity is stated over is no longer
    // the one that was registered.  Unlike the removal above there is no
    // pinned-dual escape: a rewritten row is wrong even when the dual is
    // fixed at zero, because the pair's reference residual has moved.
    if (isComplRow(cliqueextension.first)) {
      --liftedNonZeros;
      continue;
    }
    double val = 1.0;
    if (cliqueextension.second.val == 0) {
      model->row_lower_[cliqueextension.first] -= 1;
      model->row_upper_[cliqueextension.first] -= 1;
      val = -1.0;
    }
    addToMatrix(cliqueextension.first, cliqueextension.second.col, val);
  }
  extensionvars.clear();

  // now remove fixed columns and tighten domains
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (colDeleted[i]) continue;
    bool newLowerBnd = model->col_lower_[i] < domain.col_lower_[i];
    bool newUpperBnd = model->col_upper_[i] > domain.col_upper_[i];
    if (newLowerBnd)
      HPRESOLVE_CHECKED_CALL(changeColLower(i, domain.col_lower_[i]));
    if (newUpperBnd)
      HPRESOLVE_CHECKED_CALL(changeColUpper(i, domain.col_upper_[i]));
    if (domain.isFixed(i)) {
      numVarsFixed++;
      postsolve_stack.removedFixedCol(i, model->col_lower_[i], 0.0,
                                      HighsEmptySlice());
      removeFixedCol(i);
    } else {
      if (newLowerBnd) numBndsTightened++;
      if (newUpperBnd) numBndsTightened++;
    }
    // Do not check limits here: rows have already been deleted by the
    // clique table above without postsolve entries, relying on all
    // column fixings being applied to justify their redundancy.
    // HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  // finally apply substitutions
  HPRESOLVE_CHECKED_CALL(
      applyConflictGraphSubstitutions(postsolve_stack, numVarsSubstituted));

  return checkLimits(postsolve_stack);
}

std::pair<int64_t, HighsInt> HPresolve::computeProbingScore(
    HighsInt col) const {
  HighsInt implicsUp =
      mipsolver->mipdata_->cliquetable.getNumImplications(col, 1);
  HighsInt implicsDown =
      mipsolver->mipdata_->cliquetable.getNumImplications(col, 0);
  return std::make_pair(
      std::min(int64_t{5000}, static_cast<int64_t>(implicsUp) * implicsDown) /
          (int64_t{1} + static_cast<int64_t>(numProbes[col])),
      std::min(HighsInt{100}, implicsUp + implicsDown));
}

HPresolve::Result HPresolve::runProbing(HighsPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.mipPassesT);
  mipsolver->profiling_->start(kMipClockProbingPresolve);
  probingEarlyAbort = false;

  HighsInt oldNumProbed = numProbed;

  // prepare probing
  bool firstCall = false;
  Result prepareResult = prepareProbing(postsolve_stack, firstCall);
  if (prepareResult != Result::kOk) {
    mipsolver->profiling_->stop(kMipClockProbingPresolve);
    return prepareResult;
  }

  HighsDomain& domain = mipsolver->mipdata_->getDomain();
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  HighsImplications& implications = mipsolver->mipdata_->implications;

  // store binary variables in vector with their number of implications on
  // other binaries
  std::vector<std::tuple<int64_t, HighsInt, HighsInt, HighsInt>> binaries;

  if (!cliquetable.isFull()) {
    binaries.reserve(model->num_col_);
    HighsRandom random(options->random_seed);
    for (HighsInt i = 0; i != model->num_col_; ++i) {
      if (domain.isBinary(i)) {
        auto probingScore = computeProbingScore(i);
        binaries.emplace_back(-probingScore.first, -probingScore.second,
                              random.integer(), i);
      }
    }
  }
  if (!binaries.empty()) {
    // sort variables with many implications on other binaries first
    pdqsort(binaries.begin(), binaries.end());

    size_t numChangedCols = 0;
    while (domain.getChangedCols().size() != numChangedCols) {
      if (domain.isFixed(domain.getChangedCols()[numChangedCols++]))
        ++probingNumDelCol;
    }

    HighsInt numCliquesStart = cliquetable.numCliques();
    HighsInt numImplicsStart = implications.getNumImplications();
    HighsInt numDelStart = probingNumDelCol;

    auto calcNumDel = [&]() {
      return probingNumDelCol - numDelStart +
             static_cast<HighsInt>(implications.substitutions.size() +
                                   cliquetable.getSubstitutions().size());
    };

    HighsInt numDel = calcNumDel();

    int64_t splayContingent =
        cliquetable.numNeighbourhoodQueries +
        std::max(mipsolver->submip ? HighsInt{0} : HighsInt{100000},
                 10 * numNonzeros());
    HighsInt numFail = 0;

    // lambda to check if model has enough continuous variables to perform
    // lifting for probing
    auto modelHasPercentageContVars = [&](size_t percentage) {
      size_t num_cols = 0, num_cont_cols = 0;
      for (size_t col = 0; col < colsize.size(); col++) {
        if (colDeleted[col]) continue;
        num_cols++;
        if (model->integrality_[col] == HighsVarType::kContinuous)
          num_cont_cols++;
      }
      return size_t{100} * num_cont_cols >= percentage * num_cols;
    };

    // collect up to 10 lifting opportunities per row
    const size_t maxNumLiftOpps = std::max(
        size_t{100000}, size_t{10} * static_cast<size_t>(model->num_row_));

    // only search for lifting opportunities if at least 2 percent of the
    // variables in the problem are continuous
    size_t numLiftOpps = 0;
    if (mipsolver->options_mip_->mip_lifting_for_probing != -1 &&
        modelHasPercentageContVars(size_t{2})) {
      // store lifting opportunities
      implications.storeLiftingOpportunity = [&](HighsInt row, HighsInt col,
                                                 HighsInt val, double coef) {
        // complementarity rows must not be lifted (slack-function
        // change) nor removed as probing-redundant; do not store
        // opportunities for them (see also the liftingForProbing guard)
        if (isComplRow(row)) return;
        // find lifting opportunities for row
        auto& htree = liftingOpportunities[row];
        // add element
        auto insertresult = htree.insert_or_get(std::make_pair(col, val), coef);
        assert(insertresult.second);
        numLiftOpps++;
      };
    }

    // Set up logging for probing
    const bool silent = silentLog();
    HighsInt iBin = -1;
    HighsInt iBin_probed = -1;
    HighsInt num_binary = binaries.size();
    double tt = this->timer->read();
    double tt0 = tt;
    double log_tt = tt0;
    HighsInt log_iBin_probed = iBin_probed;
    auto probingLog = [&]() {
      if (silent || options->timeless_log) return;
      // Ensure that enough time has elapsed, and at least on binary
      // has been probed
      const double log_tt_interval = 5.0;
      if (tt > log_tt + log_tt_interval && iBin_probed > log_iBin_probed) {
        // Get the average rate from the start of probing
        assert(iBin_probed > 0);
        double rate0 = (tt - tt0) / double(iBin_probed);
        // Get the average rate since last logging
        HighsInt dl_iBin_probed = iBin_probed - log_iBin_probed;
        assert(dl_iBin_probed > 0);
        double rate1 = (tt - log_tt) / double(dl_iBin_probed);
        // Assess the time for probing based on the greater rate
        double rate = std::max(rate0, rate1);
        std::string rate_str =
            " (rate " + highsTimeToString(1e3 * rate) + "/ms";
        double expected_probing_finish_time =
            tt + rate * (num_binary - iBin_probed);
        std::string expected_probing_finish_time_str =
            " => expected probing finish time " +
            highsTimeSecondToString(expected_probing_finish_time) + ")";
        std::string time_str = highsTimeSecondToString(tt);
        highsLogUser(options->log_options, HighsLogType::kInfo,
                     "   Considered %d / %d binaries; %d probed %s%s %s\n",
                     int(iBin), int(num_binary), int(iBin_probed),
                     rate_str.c_str(), expected_probing_finish_time_str.c_str(),
                     time_str.c_str());
        log_tt = tt;
        log_iBin_probed = iBin_probed;
      }
    };

    for (const auto& binvar : binaries) {
      // Count the binaries considered
      iBin++;

      HighsInt i = std::get<3>(binvar);
      if (cliquetable.getSubstitution(i) != nullptr || !domain.isBinary(i))
        continue;

      // Count the binaries probed
      iBin_probed++;

      // Check for timeout
      tt = this->timer->read();
      if (tt > options->time_limit) {
        highsLogUser(options->log_options, HighsLogType::kInfo,
                     "Time limit reached in probing: "
                     "consider not using probing by setting option "
                     "presolve_rule_off to 2^%-d = %d\n",
                     int(kPresolveRuleProbing),
                     int(std::pow(int(2), int(kPresolveRuleProbing))));
        return Result::kStopped;
      }

      // Possibly log probing
      probingLog();

      bool tightenLimits = (numProbed - oldNumProbed) >= 2500;

      // when a large percentage of columns have been deleted, stop this round
      // of probing
      // if (numDel > std::max(model->num_col_ * 0.2, 1000.)) break;
      if (!tightenLimits) {
        probingEarlyAbort =
            numDel >
            std::max(HighsInt{1000}, (model->num_row_ + model->num_col_) / 20);
      } else {
        probingEarlyAbort =
            numDel >
            std::min(HighsInt{1000}, (model->num_row_ + model->num_col_) / 20);
      }
      if (probingEarlyAbort) break;

      // break in case of too many new implications to not spent ages in
      // probing
      if (cliquetable.isFull() ||
          cliquetable.numCliques() - numCliquesStart >
              std::max(HighsInt{1000000}, 2 * numNonzeros()) ||
          implications.getNumImplications() - numImplicsStart >
              std::max(HighsInt{1000000}, 2 * numNonzeros()))
        break;

      // if (numProbed % 10 == 0)
      //   printf(
      //       "numprobed=%d  numDel=%d  newcliques=%d "
      //       "numNeighbourhoodQueries=%ld  "
      //       "splayContingent=%ld\n",
      //       numProbed, numDel, cliquetable.numCliques() - numCliquesStart,
      //       cliquetable.numNeighbourhoodQueries, splayContingent);
      if (cliquetable.numNeighbourhoodQueries > splayContingent) break;

      if (probingContingent - numProbed < 0) break;

      HighsInt numBoundChgs = 0;
      HighsInt numNewCliques = -cliquetable.numCliques();
      const bool probing_result = implications.runProbing(i, numBoundChgs);
      if (!probing_result) continue;
      probingContingent += numBoundChgs;
      numNewCliques += cliquetable.numCliques();
      numNewCliques = std::max(numNewCliques, HighsInt{0});
      while (domain.getChangedCols().size() != numChangedCols) {
        if (domain.isFixed(domain.getChangedCols()[numChangedCols++]))
          ++probingNumDelCol;
      }
      HighsInt newNumDel = calcNumDel();

      if (newNumDel > numDel) {
        probingContingent += numDel;
        if (!mipsolver->submip) {
          splayContingent += 100 * (newNumDel + numDelStart);
          splayContingent += 1000 * numNewCliques;
        }
        numDel = newNumDel;
        numFail = 0;
      } else if (mipsolver->submip || numNewCliques == 0) {
        splayContingent -= (tightenLimits ? 250 : 100) * numFail;
        ++numFail;
      } else {
        splayContingent += 1000 * numNewCliques;
        numFail = 0;
      }

      ++numProbed;
      numProbes[i] += 1;

      // Stop collecting lifting opportunities if maximum is reached
      if (numLiftOpps >= maxNumLiftOpps)
        implications.storeLiftingOpportunity = nullptr;

      if (domain.infeasible()) {
        mipsolver->profiling_->stop(kMipClockProbingPresolve);
        return Result::kPrimalInfeasible;
      }
    }

    // finalise probing
    HighsInt numVarsFixed = 0;
    HighsInt numBndsTightened = 0;
    HighsInt numVarsSubstituted = 0;
    HighsInt liftedNonzeros = 0;
    HPRESOLVE_CHECKED_CALL(finaliseProbing(postsolve_stack, firstCall,
                                           numVarsFixed, numBndsTightened,
                                           numVarsSubstituted, liftedNonzeros));
    probingNumDelCol += numVarsSubstituted;

    highsLogDev(options->log_options, HighsLogType::kInfo,
                "%" HIGHSINT_FORMAT " probing evaluations: %" HIGHSINT_FORMAT
                " deleted rows, %" HIGHSINT_FORMAT
                " deleted "
                "columns, %" HIGHSINT_FORMAT " lifted nonzeros\n",
                numProbed - oldNumProbed, numDeletedRows, numDeletedCols,
                liftedNonzeros);

    // lifting for probing
    if (mipsolver->options_mip_->mip_lifting_for_probing != -1) {
      // only perform lifting if probing did not modify the problem so far
      if (numDeletedRows == 0 && numDeletedCols == 0 && liftedNonzeros == 0)
        HPRESOLVE_CHECKED_CALL(liftingForProbing(postsolve_stack));
      // clear lifting opportunities
      liftingOpportunities.clear();
      implications.storeLiftingOpportunity = nullptr;
    }
  }

  mipsolver->profiling_->stop(kMipClockProbingPresolve);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::liftingForProbing(
    HighsPostsolveStack& postsolve_stack) {
  // this method implements lifting for probing as described by Achterberg et
  // al. (2019) Presolve Reductions in Mixed Integer Programming. INFORMS
  // Journal on Computing 32(2):473-506.
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  const HighsDomain& domain = mipsolver->mipdata_->getDomain();

  // collect best lifting opportunity for each row in a vector
  typedef std::pair<HighsCliqueTable::CliqueVar, double> liftingvar;
  typedef std::tuple<HighsInt, std::vector<liftingvar>, double, HighsInt>
      liftingdata;
  std::vector<liftingdata> liftingtable;
  liftingtable.reserve(liftingOpportunities.size());

  // remember overall best score
  double bestscoretotal = -kHighsInf;

  // is lifting allowed to add non-zeros?
  const bool fillallowed = mipsolver->options_mip_->mip_lifting_for_probing > 0;

  // store clique variables and coefficients in a map
  auto comp = [](const HighsCliqueTable::CliqueVar& c1,
                 const HighsCliqueTable::CliqueVar& c2) {
    return c1.col < c2.col || (c1.col == c2.col && c1.val < c2.val);
  };
  std::map<HighsCliqueTable::CliqueVar, std::pair<double, HighsInt>,
           decltype(comp)>
      coefficients(comp);

  // consider lifting opportunities
  size_t numrowsremoved = 0;
  for (const auto& elm : liftingOpportunities) {
    // get row index and skip deleted rows; also skip complementarity
    // rows (belt for the storeLiftingOpportunity filter: lifting changes the
    // slack function, and the probing-redundancy removal below bypasses
    // checkRowRedundant's compl-row refusal)
    HighsInt row = elm.first;
    if (rowDeleted[row] || isComplRow(row)) continue;

    // do not add non-zeros to dense rows
    const bool dense =
        rowsize[row] >
        std::max(HighsInt{1000}, (model->num_col_ - numDeletedCols) / 20);

    // iterate over elements in hash tree
    const auto& htree = elm.second;
    bool isredundant = false;
    htree.for_each([&](const std::pair<HighsInt, HighsInt>& data, double coef) {
      HighsInt col = data.first;
      HighsInt val = data.second;
      HighsInt pos = findNonzero(row, col);
      isredundant = isredundant || htree.contains(std::make_pair(col, 1 - val));
      if (!dense && (fillallowed || pos != -1) && !colDeleted[col] &&
          !domain.isFixed(col))
        coefficients[HighsCliqueTable::CliqueVar{col, val}] = {coef, pos};
    });

    // remove redundant rows
    if (isredundant) {
      numrowsremoved++;
      postsolve_stack.redundantRow(row);
      removeRow(row);
      coefficients.clear();
      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
      continue;
    }

    // skip rows with empty coefficient map
    if (coefficients.empty()) continue;

    // vector to hold best clique
    std::vector<liftingvar> bestclique;
    double bestscore = -kHighsInf;
    HighsInt bestnfill = 0;

    // lambda for computing coefficient difference
    auto computeCoeffDiff = [&](double newvalue, HighsInt nzpos) {
      return std::fabs(newvalue - (nzpos == -1 ? 0 : Avalue[nzpos]));
    };

    // store candidates in a vector
    std::vector<HighsCliqueTable::CliqueVar> candidates;
    candidates.reserve(coefficients.size());
    for (const auto& elm : coefficients) {
      candidates.push_back(elm.first);
      // initialize best clique
      double score = computeCoeffDiff(elm.second.first, elm.second.second);
      if (score > bestscore) {
        bestscore = score;
        bestnfill = elm.second.second == -1 ? 1 : 0;
        bestclique = {std::make_pair(elm.first, elm.second.first)};
      }
    }

    if (candidates.size() > 1) {
      // compute cliques
      auto cliques =
          cliquetable.computeMaximalCliques(candidates, primal_feastol);

      // identify clique with highest score
      for (const auto& clique : cliques) {
        HighsCDouble score = 0;
        HighsInt nfill = 0;
        for (const auto& cliquevar : clique) {
          score += computeCoeffDiff(coefficients[cliquevar].first,
                                    coefficients[cliquevar].second);
          if (coefficients[cliquevar].second == -1) nfill++;
        }
        if (score > bestscore) {
          bestscore = static_cast<double>(score);
          bestnfill = nfill;
          bestclique.clear();
          bestclique.reserve(clique.size());
          for (const auto& cliquevar : clique) {
            bestclique.emplace_back(cliquevar, coefficients[cliquevar].first);
          }
        }
      }
    }

    // store best clique
    liftingtable.emplace_back(row, bestclique, bestscore, bestnfill);
    bestscoretotal = std::max(bestscoretotal, bestscore);
    coefficients.clear();
  }

  // lambda for computing score
  auto computeOverallScore = [&](double score, HighsInt numelms,
                                 HighsInt numfillin) {
    const double weight = 0.5;
    return weight * (score / bestscoretotal) +
           (1 - weight) * static_cast<double>(numelms - numfillin) /
               static_cast<double>(numelms);
  };

  // sort according to score
  pdqsort(
      liftingtable.begin(), liftingtable.end(),
      [&](const liftingdata& opp1, const liftingdata& opp2) {
        double score1 = computeOverallScore(
            std::get<2>(opp1), static_cast<HighsInt>(std::get<1>(opp1).size()),
            std::get<3>(opp1));
        double score2 = computeOverallScore(
            std::get<2>(opp2), static_cast<HighsInt>(std::get<1>(opp2).size()),
            std::get<3>(opp2));
        return (score1 == score2 ? std::get<0>(opp1) < std::get<0>(opp2)
                                 : score1 > score2);
      });

  // perform actual lifting
  size_t nfill = 0;
  size_t nmod = 0;
  size_t numrowsmodified = 0;
  const size_t maxnfill = std::max(10 * liftingtable.size(),
                                   static_cast<size_t>(numNonzeros()) / 100);
  for (const auto& lifting : liftingtable) {
    // get clique
    HighsInt row = std::get<0>(lifting);
    const auto& bestclique = std::get<1>(lifting);

    // check against max. fill-in
    size_t newfill = static_cast<size_t>(std::get<3>(lifting));
    if (nfill + newfill > maxnfill) break;
    nfill += newfill;
    nmod += bestclique.size() - newfill;

    // update matrix
    HighsCDouble update = 0.0;
    for (const auto& elm : bestclique) {
      // get data
      const auto& cliquevar = std::get<0>(elm);
      const double& coeff = std::get<1>(elm);
      // add non-zero to matrix
      addToMatrix(row, cliquevar.col, coeff);
      // compute term to update left-hand / right-hand side
      if (cliquevar.val == 0) update += coeff;
    }

    // update left-hand / right-hand sides
    numrowsmodified++;
    if (model->row_lower_[row] != -kHighsInf)
      model->row_lower_[row] += static_cast<double>(update);
    if (model->row_upper_[row] != kHighsInf)
      model->row_upper_[row] += static_cast<double>(update);
  }

  highsLogDev(options->log_options, HighsLogType::kInfo,
              "Lifting for probing removed %d and modified %d row(s), added %d "
              "new and modified %d existing nonzero(s)\n",
              static_cast<int>(numrowsremoved),
              static_cast<int>(numrowsmodified), static_cast<int>(nfill),
              static_cast<int>(nmod));

  return Result::kOk;
}

void HPresolve::addToMatrix(const HighsInt row, const HighsInt col,
                            const double val) {
  HighsInt pos = findNonzero(row, col);

  markChangedRow(row);
  markChangedCol(col);

  if (pos == -1) {
    if (freeslots.empty()) {
      pos = static_cast<HighsInt>(Avalue.size());
      Avalue.push_back(val);
      Arow.push_back(row);
      Acol.push_back(col);
      Anext.push_back(-1);
      Aprev.push_back(-1);
      ARleft.push_back(-1);
      ARright.push_back(-1);
    } else {
      pos = freeslots.back();
      freeslots.pop_back();
      Avalue[pos] = val;
      Arow[pos] = row;
      Acol[pos] = col;
      Aprev[pos] = -1;
    }

    link(pos);

    // remove implied bounds on row duals that where implied by this column's
    // dual constraint
    resetRowDualImpliedBoundsDerivedFromCol(col);

    // remove implied bounds on columns that where implied by this row
    resetColImpliedBoundsDerivedFromRow(row);

    // modifications to row invalidate lifting opportunities
    clearLiftingOpportunities(row);

  } else {
    double sum = Avalue[pos] + val;
    if (std::abs(sum) <= options->small_matrix_value) {
      unlink(pos);
    } else {
      // remove implied bounds on row duals that where implied by this column's
      // dual constraint
      resetRowDualImpliedBoundsDerivedFromCol(col);

      // remove implied bounds on columns that where implied by this row
      resetColImpliedBoundsDerivedFromRow(row);

      // modifications to row invalidate lifting opportunities
      clearLiftingOpportunities(row);

      // remove the locks and contribution to implied (dual) row bounds, then
      // add then again
      impliedRowBounds.remove(row, col, Avalue[pos]);
      impliedDualRowBounds.remove(col, row, Avalue[pos]);
      Avalue[pos] = sum;
      // value not zero, add new contributions and locks with opposite sign
      impliedRowBounds.add(row, col, Avalue[pos]);
      impliedDualRowBounds.add(col, row, Avalue[pos]);
    }
  }
}

HighsTripletListSlice HPresolve::getColumnVector(HighsInt col) const {
  return HighsTripletListSlice(Arow.data(), Avalue.data(), Anext.data(),
                               colhead[col]);
}

HighsTripletTreeSlicePreOrder HPresolve::getRowVector(HighsInt row) const {
  return HighsTripletTreeSlicePreOrder(
      Acol.data(), Avalue.data(), ARleft.data(), ARright.data(), rowroot[row]);
}

HighsTripletTreeSliceInOrder HPresolve::getSortedRowVector(HighsInt row) const {
  return HighsTripletTreeSliceInOrder(Acol.data(), Avalue.data(), ARleft.data(),
                                      ARright.data(), rowroot[row]);
}

void HPresolve::markRowDeleted(HighsInt row) {
  assert(!rowDeleted[row]);

  // remove equations from set of equations
  if (isEquation(row) && eqiters[row] != equations.end()) {
    equations.erase(eqiters[row]);
    eqiters[row] = equations.end();
  }

  // prevents row from being added to change vector
  complC5TouchRow(row);
  changedRowFlag[row] = true;
  rowDeleted[row] = true;
  ++numDeletedRows;
}

void HPresolve::markColDeleted(HighsInt col) {
  assert(!colDeleted[col]);

  // prevents col from being added to change vector
  complC5TouchCol(col);
  changedColFlag[col] = true;
  colDeleted[col] = true;
  ++numDeletedCols;
}

HPresolve::Result HPresolve::changeColUpper(HighsInt col, double newUpper) {
  if (model->integrality_[col] != HighsVarType::kContinuous) {
    newUpper = std::floor(newUpper + primal_feastol);
    if (newUpper == model->col_upper_[col]) return Result::kOk;
  }

  double oldUpper = model->col_upper_[col];
  model->col_upper_[col] = newUpper;

  // a tighter upper bound may no longer be strictly implied; then the <= side
  // of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, false);

  HPRESOLVE_CHECKED_CALL(checkColBounds(col));

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedVarUpper(nonzero.index(), col, nonzero.value(),
                                     oldUpper);
    markChangedRow(nonzero.index());
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::changeColLower(HighsInt col, double newLower) {
  if (model->integrality_[col] != HighsVarType::kContinuous) {
    newLower = std::ceil(newLower - primal_feastol);
    if (newLower == model->col_lower_[col]) return Result::kOk;
  }

  double oldLower = model->col_lower_[col];
  model->col_lower_[col] = newLower;

  // a tighter lower bound may no longer be strictly implied; then the >= side
  // of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, true);

  HPRESOLVE_CHECKED_CALL(checkColBounds(col));

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedVarLower(nonzero.index(), col, nonzero.value(),
                                     oldLower);
    markChangedRow(nonzero.index());
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::changeColBounds(HighsInt col, double newLower,
                                             double newUpper) {
  if (newLower > model->col_upper_[col]) {
    // change upper bound first
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, newUpper));
    HPRESOLVE_CHECKED_CALL(changeColLower(col, newLower));
  } else {
    // change lower bound first
    HPRESOLVE_CHECKED_CALL(changeColLower(col, newLower));
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, newUpper));
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::checkColBounds(HighsInt col, bool* isFixed) {
  assert(!colDeleted[col]);
  double boundDiff = model->col_upper_[col] - model->col_lower_[col];
  if (isFixed != nullptr) *isFixed = false;
  if (boundDiff <= primal_feastol &&
      (boundDiff <= options->small_matrix_value ||
       getMaxAbsColVal(col) * boundDiff <= primal_feastol)) {
    // check for primal infeasibility
    if (boundDiff < -primal_feastol) return Result::kPrimalInfeasible;
    // check for unboundedness
    if (std::abs(model->col_lower_[col]) == kHighsInf)
      return Result::kDualInfeasible;
    // column is fixed
    if (isFixed != nullptr) *isFixed = true;
  }
  return Result::kOk;
}

void HPresolve::changeRowDualUpper(HighsInt row, double newUpper) {
  double oldUpper = rowDualUpper[row];
  rowDualUpper[row] = newUpper;

  // printf("tightening upper bound of column %" HIGHSINT_FORMAT " from %.15g to
  // %.15g\n", col,
  //        oldUpper, newUpper);
  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedVarUpper(nonzero.index(), row, nonzero.value(),
                                         oldUpper);
    markChangedCol(nonzero.index());
  }
}

void HPresolve::changeRowDualLower(HighsInt row, double newLower) {
  double oldLower = rowDualLower[row];
  rowDualLower[row] = newLower;
  // printf("tightening lower bound of column %" HIGHSINT_FORMAT " from %.15g to
  // %.15g\n", col,
  //        oldLower, newLower);

  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedVarLower(nonzero.index(), row, nonzero.value(),
                                         oldLower);
    markChangedCol(nonzero.index());
  }
}

void HPresolve::changeImplColUpper(HighsInt col, double newUpper,
                                   HighsInt originRow) {
  // Do not record implied bounds for a complementarity member. The LP
  // relaxation omits complementarity, so an implied bound on a member
  // (slack/dual) can be invalid; recording it lets downstream reductions treat
  // the member as implied-free / push its bound, ultimately fixing it or
  // collapsing the (KKT) row it lives in. Member bounds are managed only by
  // complementarityBoundTighten. See hasComplementarity().
  if (hasComplementarity() && isComplMember(col)) return;
  double oldImplUpper = implColUpper[col];
  HighsInt oldUpperSource = colUpperSource[col];
  if (oldImplUpper >= model->col_upper_[col] - primal_feastol &&
      newUpper < model->col_upper_[col] - primal_feastol) {
    // the dual constraint can be considered a >= constraint and was free, or a
    // <= constraint before
    markChangedCol(col);
  }
  bool newImpliedFree =
      isLowerImplied(col) &&
      oldImplUpper > model->col_upper_[col] + primal_feastol &&
      newUpper <= model->col_upper_[col] + primal_feastol;

  // remember the source of this upper bound, so that we can correctly identify
  // weak domination
  if (oldUpperSource != originRow) {
    if (oldUpperSource != -1 && oldUpperSource != colLowerSource[col])
      colImplSourceByRow[oldUpperSource].erase(col);
    if (originRow != -1) colImplSourceByRow[originRow].emplace(col);

    colUpperSource[col] = originRow;
  }

  // update implied bound
  implColUpper[col] = newUpper;

  // if the implied upper bound was relaxed, the upper bound may no longer be
  // strictly implied; then the <= side of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, false);

  // if the old and the new implied bound are not better than the upper bound,
  // nothing needs to be updated
  if (!newImpliedFree &&
      std::min(oldImplUpper, newUpper) >= model->col_upper_[col])
    return;

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedImplVarUpper(nonzero.index(), col, nonzero.value(),
                                         oldImplUpper, oldUpperSource);
    if (newImpliedFree && isDualImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(nonzero.index(), col);

    markChangedRow(nonzero.index());
  }
}

void HPresolve::changeImplColLower(HighsInt col, double newLower,
                                   HighsInt originRow) {
  // See changeImplColUpper: never record implied bounds for a complementarity
  // member (they can be invalid under complementarity and drive it empty/fixed).
  if (hasComplementarity() && isComplMember(col)) return;
  double oldImplLower = implColLower[col];
  HighsInt oldLowerSource = colLowerSource[col];
  if (oldImplLower <= model->col_lower_[col] + primal_feastol &&
      newLower > model->col_lower_[col] + primal_feastol) {
    // the dual constraint can additionally be considered a <= constraint and
    // was free, or a >= constraint before
    markChangedCol(col);
  }
  bool newImpliedFree =
      isUpperImplied(col) &&
      oldImplLower < model->col_lower_[col] - primal_feastol &&
      newLower >= model->col_lower_[col] - primal_feastol;

  // remember the source of this lower bound, so that we can correctly identify
  // weak domination
  if (oldLowerSource != originRow) {
    if (oldLowerSource != -1 && oldLowerSource != colUpperSource[col])
      colImplSourceByRow[oldLowerSource].erase(col);
    if (originRow != -1) colImplSourceByRow[originRow].emplace(col);

    colLowerSource[col] = originRow;
  }

  // update implied bound
  implColLower[col] = newLower;

  // if the implied lower bound was relaxed, the lower bound may no longer be
  // strictly implied; then the >= side of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, true);

  // if the old and the new implied bound are not better than the lower bound,
  // nothing needs to be updated
  if (!newImpliedFree &&
      std::max(oldImplLower, newLower) <= model->col_lower_[col])
    return;

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedImplVarLower(nonzero.index(), col, nonzero.value(),
                                         oldImplLower, oldLowerSource);
    if (newImpliedFree && isDualImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(nonzero.index(), col);

    markChangedRow(nonzero.index());
  }
}

void HPresolve::changeImplRowDualUpper(HighsInt row, double newUpper,
                                       HighsInt originCol) {
  double oldImplUpper = implRowDualUpper[row];
  HighsInt oldUpperSource = rowDualUpperSource[row];

  if (oldImplUpper >= -options->dual_feasibility_tolerance &&
      newUpper < -options->dual_feasibility_tolerance)
    markChangedRow(row);

  bool newDualImplied =
      !isDualImpliedFree(row) &&
      oldImplUpper > rowDualUpper[row] + options->dual_feasibility_tolerance &&
      newUpper <= rowDualUpper[row] + options->dual_feasibility_tolerance;

  // remember the source of this upper bound, so that we can correctly identify
  // weak domination
  if (oldUpperSource != originCol) {
    if (oldUpperSource != -1 && oldUpperSource != rowDualLowerSource[row])
      implRowDualSourceByCol[oldUpperSource].erase(row);
    if (originCol != -1) implRowDualSourceByCol[originCol].emplace(row);

    rowDualUpperSource[row] = originCol;
  }

  // update implied bound
  implRowDualUpper[row] = newUpper;

  // nothing needs to be updated
  if (!newDualImplied && std::min(oldImplUpper, newUpper) >= rowDualUpper[row])
    return;

  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedImplVarUpper(
        nonzero.index(), row, nonzero.value(), oldImplUpper, oldUpperSource);
    markChangedCol(nonzero.index());

    if (newDualImplied && isImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(row, nonzero.index());
  }
}

void HPresolve::changeImplRowDualLower(HighsInt row, double newLower,
                                       HighsInt originCol) {
  double oldImplLower = implRowDualLower[row];
  HighsInt oldLowerSource = rowDualLowerSource[row];

  if (oldImplLower <= options->dual_feasibility_tolerance &&
      newLower > options->dual_feasibility_tolerance)
    markChangedRow(row);

  bool newDualImplied =
      !isDualImpliedFree(row) &&
      oldImplLower < rowDualLower[row] - options->dual_feasibility_tolerance &&
      newLower >= rowDualLower[row] - options->dual_feasibility_tolerance;

  // remember the source of this lower bound, so that we can correctly identify
  // weak domination
  if (oldLowerSource != originCol) {
    if (oldLowerSource != -1 && oldLowerSource != rowDualUpperSource[row])
      implRowDualSourceByCol[oldLowerSource].erase(row);
    if (originCol != -1) implRowDualSourceByCol[originCol].emplace(row);

    rowDualLowerSource[row] = originCol;
  }

  // update implied bound
  implRowDualLower[row] = newLower;

  // nothing needs to be updated
  if (!newDualImplied && std::max(oldImplLower, newLower) <= rowDualLower[row])
    return;

  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedImplVarLower(
        nonzero.index(), row, nonzero.value(), oldImplLower, oldLowerSource);
    markChangedCol(nonzero.index());

    if (newDualImplied && isImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(row, nonzero.index());
  }
}

HPresolve::Result HPresolve::scaleMIP(HighsPostsolveStack& postsolve_stack) {
  for (HighsInt i = 0; i < model->num_row_; ++i) {
    if (rowDeleted[i] || rowsize[i] < 1 ||
        rowsizeInteger[i] + rowsizeImplInt[i] == rowsize[i])
      continue;
    storeRow(i);

    double maxAbsVal = 0.0;

    for (size_t j = 0; j < rowpositions.size(); ++j) {
      HighsInt nzPos = rowpositions[j];
      if (model->integrality_[Acol[nzPos]] != HighsVarType::kContinuous)
        continue;

      maxAbsVal = std::max(std::abs(Avalue[nzPos]), maxAbsVal);
    }

    assert(maxAbsVal != 0.0);

    double scale = std::exp2(std::round(-std::log2(maxAbsVal)));
    if (scale == 1.0) continue;

    if (model->row_upper_[i] == kHighsInf) scale = -scale;

    scaleStoredRow(i, scale);
  }

  for (HighsInt i = 0; i < model->num_col_; ++i) {
    if (colDeleted[i] || colsize[i] < 1 ||
        model->integrality_[i] != HighsVarType::kContinuous)
      continue;
    // A bound-aware pair's reference bound (bound_val) is a snapshot in
    // this column's ORIGINAL units.  A pure scaling changes the units but
    // -- deliberately -- not origColZeroSetChanged, so the remap would
    // carry a bound_val that no longer means the column's bound: the
    // propagation/branching pins would then act at the wrong value.  Skip
    // such primals; zero-bound members are scale-invariant and stay
    // eligible.
    if (i < (HighsInt)colBoundPairPrimal.size() && colBoundPairPrimal[i])
      continue;

    double maxAbsVal = 0;

    for (const HighsSliceNonzero& nonz : getColumnVector(i)) {
      maxAbsVal = std::max(std::abs(nonz.value()), maxAbsVal);
    }

    double scale = std::exp2(std::round(-std::log2(maxAbsVal)));
    if (scale == 1.0) continue;

    HPRESOLVE_CHECKED_CALL(transformColumn(postsolve_stack, i, scale, 0.0));
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::applyConflictGraphSubstitutions(
    HighsPostsolveStack& postsolve_stack, HighsInt& numDelCol) {
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  HighsImplications& implications = mipsolver->mipdata_->implications;
  for (const auto& substitution : implications.substitutions) {
    if (colDeleted[substitution.substcol] || colDeleted[substitution.staycol])
      continue;

    // Never substitute out a complementarity-pair column (same rule as
    // doubletonEq above).  HighsImplications records substcol = implcol for
    // ANY column fixed on both branches of a binary probe, so a continuous
    // lambda/slack member is a legal target here on any KKT model with an
    // integer leader column.  substitute() only ASSERTS this, which is a
    // no-op in Release: the member would be markColDeleted'd with no
    // complColFixValue entry, and shrinkProblem then drops the pair with no
    // verdict -- the complementarity constraint silently disappears and the
    // model is relaxed.  Unlike doubletonEq we cannot swap the roles here:
    // the affine direction is fixed by the recorded implication.
    if (isComplMember(substitution.substcol)) continue;

    ++numDelCol;

    postsolve_stack.doubletonEquation(
        -1, substitution.substcol, substitution.staycol, 1.0,
        -substitution.scale, substitution.offset,
        model->col_lower_[substitution.substcol],
        model->col_upper_[substitution.substcol], 0.0, false, false,
        HighsPostsolveStack::RowType::kEq, HighsEmptySlice());
    markColDeleted(substitution.substcol);
    substitute(substitution.substcol, substitution.staycol, substitution.offset,
               substitution.scale);
    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  implications.substitutions.clear();

  for (HighsCliqueTable::Substitution subst : cliquetable.getSubstitutions()) {
    if (colDeleted[subst.substcol] || colDeleted[subst.replace.col]) continue;

    // Same complementarity refusal as the implication loop above.
    if (isComplMember(subst.substcol)) continue;

    double scale;
    double offset;

    ++numDelCol;

    if (subst.replace.val == 0) {
      scale = -1.0;
      offset = 1.0;
    } else {
      scale = 1.0;
      offset = 0.0;
    }

    postsolve_stack.doubletonEquation(
        -1, subst.substcol, subst.replace.col, 1.0, -scale, offset,
        model->col_lower_[subst.substcol], model->col_upper_[subst.substcol],
        0.0, false, false, HighsPostsolveStack::RowType::kEq,
        HighsEmptySlice());
    markColDeleted(subst.substcol);
    substitute(subst.substcol, subst.replace.col, offset, scale);
    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  cliquetable.getSubstitutions().clear();

  return Result::kOk;
}

void HPresolve::getRowPositions(HighsInt row,
                                std::vector<HighsInt>& myrowpositions) const {
  myrowpositions.clear();

  auto rowvector = getSortedRowVector(row);
  for (auto rowiter = rowvector.begin(); rowiter != rowvector.end(); ++rowiter)
    myrowpositions.push_back(rowiter.position());
  if (complTimingEnabled) {
    ++complTiming.nStoreRowCalls;
    complTiming.nStoreRowNz += (int64_t)myrowpositions.size();
  }
}

void HPresolve::storeRow(HighsInt row) { getRowPositions(row, rowpositions); }

HighsTripletPositionSlice HPresolve::getStoredRow() const {
  return HighsTripletPositionSlice(Acol.data(), Avalue.data(),
                                   rowpositions.data(), rowpositions.size());
}

bool HPresolve::okFromCSC(const std::vector<double>& Aval,
                          const std::vector<HighsInt>& Aindex,
                          const std::vector<HighsInt>& Astart) {
  Avalue.clear();
  Acol.clear();
  Arow.clear();

  freeslots.clear();
  if (!okAssign(colhead, model->num_col_, HighsInt{-1})) return false;
  if (!okAssign(rowroot, model->num_row_, HighsInt{-1})) return false;
  if (!okAssign(colsize, model->num_col_)) return false;
  if (!okAssign(rowsize, model->num_row_)) return false;
  if (!okAssign(rowsizeInteger, model->num_row_)) return false;
  if (!okAssign(rowsizeImplInt, model->num_row_)) return false;

  impliedRowBounds.setNumSums(0);
  impliedDualRowBounds.setNumSums(0);
  impliedRowBounds.setBoundArrays(
      model->col_lower_.data(), model->col_upper_.data(), implColLower.data(),
      implColUpper.data(), colLowerSource.data(), colUpperSource.data());
  impliedRowBounds.setNumSums(model->num_row_);
  impliedDualRowBounds.setBoundArrays(
      rowDualLower.data(), rowDualUpper.data(), implRowDualLower.data(),
      implRowDualUpper.data(), rowDualLowerSource.data(),
      rowDualUpperSource.data());
  impliedDualRowBounds.setNumSums(model->num_col_);

  HighsInt ncol = static_cast<HighsInt>(Astart.size()) - 1;
  assert(static_cast<size_t>(ncol) == colhead.size());
  HighsInt nnz = static_cast<HighsInt>(Aval.size());

  Avalue = Aval;
  if (!okReserve(Acol, nnz)) return false;
  if (!okReserve(Arow, nnz)) return false;

  for (HighsInt i = 0; i != ncol; ++i) {
    HighsInt collen = Astart[i + 1] - Astart[i];
    Acol.insert(Acol.end(), collen, i);
    Arow.insert(Arow.end(), Aindex.begin() + Astart[i],
                Aindex.begin() + Astart[i + 1]);
  }

  if (!okResize(Anext, nnz)) return false;
  if (!okResize(Aprev, nnz)) return false;
  if (!okResize(ARleft, nnz)) return false;
  if (!okResize(ARright, nnz)) return false;
  for (HighsInt pos = 0; pos != nnz; ++pos) link(pos);

  if (equations.empty()) {
    pendingEqReinsert.clear();
    try {
      eqiters.assign(model->num_row_, equations.end());
      eqReinsertPending.assign(model->num_row_, 0);
      pendingEqKey.assign(model->num_row_, 0);
    } catch (const std::bad_alloc& e) {
      printf("HPresolve::okFromCSC eqiters.assign fails with %s\n", e.what());
      return false;
    }
    for (HighsInt i = 0; i != model->num_row_; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

bool HPresolve::okFromCSR(const std::vector<double>& ARval,
                          const std::vector<HighsInt>& ARindex,
                          const std::vector<HighsInt>& ARstart) {
  Avalue.clear();
  Acol.clear();
  Arow.clear();

  freeslots.clear();
  if (!okAssign(colhead, model->num_col_, HighsInt{-1})) return false;
  if (!okAssign(rowroot, model->num_row_, HighsInt{-1})) return false;
  if (!okAssign(colsize, model->num_col_)) return false;
  if (!okAssign(rowsize, model->num_row_)) return false;
  if (!okAssign(rowsizeInteger, model->num_row_)) return false;
  if (!okAssign(rowsizeImplInt, model->num_row_)) return false;

  impliedRowBounds.setNumSums(0);
  impliedDualRowBounds.setNumSums(0);
  impliedRowBounds.setBoundArrays(
      model->col_lower_.data(), model->col_upper_.data(), implColLower.data(),
      implColUpper.data(), colLowerSource.data(), colUpperSource.data());
  impliedRowBounds.setNumSums(model->num_row_);
  impliedDualRowBounds.setBoundArrays(
      rowDualLower.data(), rowDualUpper.data(), implRowDualLower.data(),
      implRowDualUpper.data(), rowDualLowerSource.data(),
      rowDualUpperSource.data());
  impliedDualRowBounds.setNumSums(model->num_col_);

  HighsInt nrow = static_cast<HighsInt>(ARstart.size()) - 1;
  assert(static_cast<size_t>(nrow) == rowroot.size());
  HighsInt nnz = static_cast<HighsInt>(ARval.size());

  Avalue = ARval;
  if (!okReserve(Acol, nnz)) return false;
  if (!okReserve(Arow, nnz)) return false;
  //  entries.reserve(nnz);

  for (HighsInt i = 0; i != nrow; ++i) {
    Arow.insert(Arow.end(), ARstart[i + 1] - ARstart[i], i);
    Acol.insert(Acol.end(), ARindex.begin() + ARstart[i],
                ARindex.begin() + ARstart[i + 1]);
  }

  if (!okResize(Anext, nnz)) return false;
  if (!okResize(Aprev, nnz)) return false;
  if (!okResize(ARleft, nnz)) return false;
  if (!okResize(ARright, nnz)) return false;
  for (HighsInt pos = 0; pos != nnz; ++pos) link(pos);

  if (equations.empty()) {
    pendingEqReinsert.clear();
    try {
      eqiters.assign(nrow, equations.end());
      eqReinsertPending.assign(nrow, 0);
      pendingEqKey.assign(nrow, 0);
    } catch (const std::bad_alloc& e) {
      printf("HPresolve::okFromCSR eqiters.assign fails with %s\n", e.what());
      return false;
    }
    for (HighsInt i = 0; i != nrow; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

HighsInt HPresolve::countFillin(HighsInt row) {
  HighsInt fillin = 0;
  for (HighsInt rowiter : rowpositions) {
    if (findNonzero(row, Acol[rowiter]) == -1) fillin += 1;
  }

  return fillin;
}

bool HPresolve::checkFillin(HighsHashTable<HighsInt, HighsInt>& fillinCache,
                            HighsInt row, HighsInt col) {
  // check numerics against markowitz tolerance
  assert(rowpositions.size() == static_cast<size_t>(rowsize[row]));

  // check fillin against max fillin
  HighsInt fillin = -(rowsize[row] + colsize[col] - 1);

#if 1
  // first use fillin for rows where it is already computed
  for (HighsInt coliter = colhead[col]; coliter != -1;
       coliter = Anext[coliter]) {
    if (Arow[coliter] == row) continue;

    auto cachedFillin = fillinCache.find(Arow[coliter]);
    if (cachedFillin == nullptr) continue;

    fillin += (*cachedFillin - 1);
    if (fillin > options->presolve_substitution_maxfillin) return false;
  }

  // iterate over rows of substituted column again to count the fillin for the
  // remaining rows
  for (HighsInt coliter = colhead[col]; coliter != -1;
       coliter = Anext[coliter]) {
    assert(Acol[coliter] == col);

    if (Arow[coliter] == row) continue;

    HighsInt& cachedFillin = fillinCache[Arow[coliter]];

    if (cachedFillin != 0) continue;

    HighsInt rowfillin = countFillin(Arow[coliter]);
    cachedFillin = rowfillin + 1;
    fillin += rowfillin;

    if (fillin > options->presolve_substitution_maxfillin) return false;
    // we count a fillin of 1 if the column is not present in the row and
    // a fillin of zero otherwise. the fillin for the substituted column
    // itself was already counted before the loop so we skip that entry.
  }
#else
  for (HighsInt rowiter : rowpositions) {
    if (rowiter == pos) continue;
    for (coliter = colhead[col]; coliter != -1; coliter = Anext[coliter]) {
      assert(Acol[coliter] == col);

      if (rowiter != coliter &&
          findNonzero(Arow[coliter], Acol[rowiter]) == -1) {
        if (fillin == maxfillin) return false;
        fillin += 1;
      }
    }
  }
#endif

  return true;
}

void HPresolve::reinsertEquation(HighsInt row) {
  if (complTimingEnabled) ++complTiming.nReinsertEq;
  // check if this is an equation row and it now has a different size: the
  // key to compare is the one the eager path would hold, which is a queued
  // re-key while one is pending
  if (isEquation(row) && eqiters[row] != equations.end() &&
      (eqDeferActive && eqReinsertPending[row] ? pendingEqKey[row]
                                               : eqiters[row]->first) !=
          rowsize[row]) {
    // Outside a reader, only remember that this row's key is stale: the same
    // dense row is re-keyed thousands of times while a column batch is being
    // removed, and only the last state is ever observed.  See the comment on
    // pendingEqReinsert in HPresolve.h.  The batching must never change the
    // presolved model.
    if (eqDeferActive) {
      // Last write wins, exactly as the eager path's last erase+insert would.
      pendingEqKey[row] = rowsize[row];
      if (!eqReinsertPending[row]) {
        eqReinsertPending[row] = 1;
        pendingEqReinsert.push_back(row);
      }
      return;
    }
    if (complTimingEnabled) ++complTiming.nReinsertEqDone;
    // if that is the case reinsert it into the equation set that is ordered
    // by sparsity
    equations.erase(eqiters[row]);
    eqiters[row] = equations.emplace(rowsize[row], row).first;
  }
}

void HPresolve::flushEquationReinserts() {
  if (pendingEqReinsert.empty()) return;
  for (HighsInt row : pendingEqReinsert) {
    if (row < 0 || row >= (HighsInt)eqReinsertPending.size()) continue;
    eqReinsertPending[row] = 0;
    // Replay the queued key, NOT the current rowsize, and do not re-test
    // isEquation/rowDeleted: those are properties of flush time, whereas the
    // eager path decided at re-key time.  A row deleted since it was queued
    // was erased from the set by markRowDeleted, which also reset its
    // iterator to end(), so the first test covers deletion; a row re-keyed
    // back to its stored size is caught by the second.  Both are no-ops here
    // exactly as they would be for the eager version.
    if (eqiters[row] == equations.end()) continue;
    if (eqiters[row]->first == pendingEqKey[row]) continue;
    if (complTimingEnabled) ++complTiming.nReinsertEqDone;
    equations.erase(eqiters[row]);
    eqiters[row] = equations.emplace(pendingEqKey[row], row).first;
  }
  pendingEqReinsert.clear();
}

HPresolve::Result HPresolve::transformColumn(
    HighsPostsolveStack& postsolve_stack, HighsInt col, double scale,
    double constant) {
  // replace column x by x = scale * x' + constant
  if (mipsolver != nullptr)
    mipsolver->mipdata_->implications.columnTransformed(col, scale, constant);

  // Record template-support transforms for the merge veto (review finding
  // C1): a duplicate-column merge AFTER this transform is unrescuable by
  // the pair rewrite (the captured merged variable lives in transformed
  // space).  Only tracked once the veto index is built and active, so the
  // set stays empty on non-template instances.
  ensureSdTplVetoIndex();
  if (sdTplVetoActive) {
    const HighsInt oc = postsolve_stack.getOrigColIndex(col);
    if (sdTplCoef.count(oc) || sdTplUcolLink.count(oc))
      sdTplTransformedCol.insert(oc);
  }

  postsolve_stack.linearTransform(col, scale, constant);

  // new variable x' has the following bounds:
  // scale > 0 --> (lb - constant) / scale <= x' <= (ub - constant) / scale
  // scale < 0 --> (ub - constant) / scale <= x' <= (lb - constant) / scale
  // each matrix coefficient a will be replaced by scale * a and, therefore, the
  // contributions to the constraint activities will change as follows:
  // a * lb --> (a * scale) * (lb - constant) / scale = a * (lb - constant)
  // a * ub --> (a * scale) * (ub - constant) / scale = a * (ub - constant).
  // therefore, for now the scaling can be neglected and the bounds on
  // constraint activities can be updated using the constant term.
  if (constant != 0.0) {
    double oldLower = model->col_lower_[col];
    double oldUpper = model->col_upper_[col];
    model->col_upper_[col] -= constant;
    model->col_lower_[col] -= constant;

    for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
      impliedRowBounds.updatedVarLower(nonzero.index(), col, nonzero.value(),
                                       oldLower);
      impliedRowBounds.updatedVarUpper(nonzero.index(), col, nonzero.value(),
                                       oldUpper);
    }

    double oldImplLower = implColLower[col];
    double oldImplUpper = implColUpper[col];
    implColLower[col] -= constant;
    implColUpper[col] -= constant;

    for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
      impliedRowBounds.updatedImplVarLower(nonzero.index(), col,
                                           nonzero.value(), oldImplLower,
                                           colLowerSource[col]);
      impliedRowBounds.updatedImplVarUpper(nonzero.index(), col,
                                           nonzero.value(), oldImplUpper,
                                           colUpperSource[col]);
    }
  }

  // now apply the scaling, which does not change the contributions to the
  // implied row bounds, but requires adjusting the implied bounds of the
  // columns dual constraint
  impliedDualRowBounds.sumScaled(col, scale);

  double boundScale = 1.0 / scale;
  model->col_lower_[col] *= boundScale;
  model->col_upper_[col] *= boundScale;
  implColLower[col] *= boundScale;
  implColUpper[col] *= boundScale;

  if (scale < 0) {
    std::swap(model->col_lower_[col], model->col_upper_[col]);
    std::swap(implColLower[col], implColUpper[col]);
    std::swap(colLowerSource[col], colUpperSource[col]);
  }

  model->offset_ += model->col_cost_[col] * constant;
  model->col_cost_[col] *= scale;

  for (HighsInt coliter = colhead[col]; coliter != -1;
       coliter = Anext[coliter]) {
    double val = Avalue[coliter];
    Avalue[coliter] *= scale;
    HighsInt row = Arow[coliter];
    double rowConstant = val * constant;
    if (model->row_lower_[row] != -kHighsInf)
      model->row_lower_[row] -= rowConstant;
    if (model->row_upper_[row] != kHighsInf)
      model->row_upper_[row] -= rowConstant;
  }

  // finally, use utility methods for rounding scaled bounds of
  // integer-constrained variables and updating bounds on constraint activities
  // accordingly. this should not be done before the preceding bound updates
  // (scaling and swaps) and matrix updates. we rely on the integrality status
  // being already updated to the newly scaled column by the caller, if
  // necessary.
  if (model->integrality_[col] != HighsVarType::kContinuous)
    HPRESOLVE_CHECKED_CALL(
        changeColBounds(col, model->col_lower_[col], model->col_upper_[col]));

  markChangedCol(col);
  return Result::kOk;
}

void HPresolve::scaleRow(HighsInt row, double scale, bool integral) {
  storeRow(row);

  scaleStoredRow(row, scale, integral);
}

void HPresolve::scaleStoredRow(HighsInt row, double scale, bool integral) {
  // A row residual in presolved units is `scale` times the original one;
  // the MIP keeps the product per original row (issue #36: tolerances the
  // MIP applies in presolved units mean |1/scale| times more originally).
  if (mipsolver != nullptr && runPostsolveStack != nullptr &&
      (!model->bilevel_.pairs.empty() || !model->bilevel_.row_pairs.empty()))
    mipsolver->mipdata_->notePresolveRowScale(
        runPostsolveStack->getOrigRowIndex(row), scale);
  complC5TouchRow(row);
  model->row_upper_[row] *= scale;
  model->row_lower_[row] *= scale;
  implRowDualLower[row] /= scale;
  implRowDualUpper[row] /= scale;

  if (integral) {
    if (model->row_upper_[row] != kHighsInf)
      model->row_upper_[row] = std::round(model->row_upper_[row]);
    if (model->row_lower_[row] != -kHighsInf)
      model->row_lower_[row] = std::round(model->row_lower_[row]);
  }

  for (size_t j = 0; j < rowpositions.size(); ++j) {
    Avalue[rowpositions[j]] *= scale;
    if (std::abs(Avalue[rowpositions[j]]) <= options->small_matrix_value)
      unlink(rowpositions[j]);
  }

  impliedRowBounds.sumScaled(row, scale);
  if (scale < 0) {
    std::swap(rowDualLower[row], rowDualUpper[row]);
    std::swap(implRowDualLower[row], implRowDualUpper[row]);
    std::swap(rowDualLowerSource[row], rowDualUpperSource[row]);
    std::swap(model->row_lower_[row], model->row_upper_[row]);
    // A negative scale swaps which row bound is which, so a complementarity
    // row pair's reference SIDE moves with it: flip at_upper (the pair's
    // residual, scaled by |scale|, is now measured from the other field).
    // The reference VALUE needs no lockstep here -- in-presolve consumers
    // read it live from the at_upper side, and bound_val is re-synced on
    // presolve exit (see HighsComplementarityRowPair).
    if (isComplRow(row))
      for (auto& rpair : model->bilevel_.row_pairs)
        if (rpair.first == row) rpair.at_upper = !rpair.at_upper;
  }
}

void HPresolve::substitute(HighsInt row, HighsInt col, double rhs) {
  // Complementarity-member columns must never reach here: they are excluded
  // from free-column substitution and from being the substituted column in
  // doubleton equations (see isComplMember guards).
  assert(!isComplMember(col));
  assert(!rowDeleted[row]);
  assert(!colDeleted[col]);
  HighsInt pos = findNonzero(row, col);
  assert(pos != -1);

  assert(Arow[pos] == row);
  assert(Acol[pos] == col);
  double substrowscale = -1.0 / Avalue[pos];
  assert(isImpliedFree(col));

  markRowDeleted(row);
  markColDeleted(col);

  // substitute the column in each row where it occurs
  for (HighsInt coliter = colhead[col]; coliter != -1;) {
    HighsInt colrow = Arow[coliter];
    double colval = Avalue[coliter];

    // walk to the next position before doing any modifications, because
    // the current position will be deleted in the loop below
    assert(Acol[coliter] == col);
    HighsInt colpos = coliter;
    coliter = Anext[coliter];

    // skip the row that is used for substitution
    if (row == colrow) continue;

    assert(findNonzero(colrow, col) != -1);

    // cancels out and bounds of dual row for this column do not need to be
    // updated
    unlink(colpos);

    // printf("\nbefore substitution: ");
    // debugPrintRow(colrow);

    // determine the scale for the substitution row for addition to this row
    double scale = colval * substrowscale;

    // adjust the sides
    if (model->row_lower_[colrow] != -kHighsInf)
      model->row_lower_[colrow] += scale * rhs;

    if (model->row_upper_[colrow] != kHighsInf)
      model->row_upper_[colrow] += scale * rhs;

    for (HighsInt rowiter : rowpositions) {
      assert(Arow[rowiter] == row);

      if (Acol[rowiter] != col)
        addToMatrix(colrow, Acol[rowiter], scale * Avalue[rowiter]);
    }

    // check if this is an equation row and it now has a different size
    reinsertEquation(colrow);
    // printf("after substitution: ");
    // debugPrintRow(colrow);
  }

  assert(colsize[col] == 1);

  // substitute column in the objective function
  if (model->col_cost_[col] != 0.0) {
    HighsCDouble objscale =
        static_cast<HighsCDouble>(model->col_cost_[col]) * substrowscale;
    model->offset_ = static_cast<double>(model->offset_ - objscale * rhs);
    assert(std::isfinite(model->offset_));
    for (HighsInt rowiter : rowpositions) {
      // printf("changing col cost to %g = %g + %g * %g\n",
      // double(model->col_cost_[Acol[rowiter]] + objscale * Avalue[rowiter]),
      // model->col_cost_[Acol[rowiter]], double(objscale), Avalue[rowiter]);
      model->col_cost_[Acol[rowiter]] = static_cast<double>(
          model->col_cost_[Acol[rowiter]] + objscale * Avalue[rowiter]);
      if (std::abs(model->col_cost_[Acol[rowiter]]) <=
          options->small_matrix_value)
        model->col_cost_[Acol[rowiter]] = 0.0;
    }
    assert(std::abs(model->col_cost_[col]) <=
           std::max(options->dual_feasibility_tolerance,
                    static_cast<double>(kHighsTiny * abs(objscale))));
    model->col_cost_[col] = 0.0;
  }

  // finally remove the entries of the row that was used for substitution
  for (HighsInt rowiter : rowpositions) unlink(rowiter);
}

void HPresolve::toCSC(std::vector<double>& Aval, std::vector<HighsInt>& Aindex,
                      std::vector<HighsInt>& Astart) {
  // set up the column starts using the column size array
  size_t numcol = colsize.size();
  Astart.resize(numcol + 1);
  HighsInt nnz = 0;
  for (size_t i = 0; i != numcol; ++i) {
    Astart[i] = nnz;
    nnz += colsize[i];
  }
  Astart[numcol] = nnz;

  // now setup the entries of the CSC matrix
  // we reuse the colsize array to count down to zero
  // for determining the position of each nonzero
  Aval.resize(nnz);
  Aindex.resize(nnz);
  size_t numslots = Avalue.size();
  assert(numslots - freeslots.size() == static_cast<size_t>(nnz));
  for (size_t i = 0; i != numslots; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(Acol[i] >= 0 && Acol[i] < model->num_col_);
    HighsInt pos = Astart[Acol[i] + 1] - colsize[Acol[i]];
    --colsize[Acol[i]];
    assert(colsize[Acol[i]] >= 0);
    Aval[pos] = Avalue[i];
    Aindex[pos] = Arow[i];
  }
}

void HPresolve::toCSR(std::vector<double>& ARval,
                      std::vector<HighsInt>& ARindex,
                      std::vector<HighsInt>& ARstart) {
  // set up the row starts using the row size array
  size_t numrow = rowsize.size();
  ARstart.resize(numrow + 1);
  HighsInt nnz = 0;
  for (size_t i = 0; i != numrow; ++i) {
    ARstart[i] = nnz;
    nnz += rowsize[i];
  }
  ARstart[numrow] = nnz;

  // now setup the entries of the CSC matrix
  // we reuse the colsize array to count down to zero
  // for determining the position of each nonzero
  ARval.resize(nnz);
  ARindex.resize(nnz);
  for (HighsInt i = 0; i != nnz; ++i) {
    if (Avalue[i] == 0.0) continue;
    HighsInt pos = ARstart[Arow[i] + 1] - rowsize[Arow[i]];
    --rowsize[Arow[i]];
    assert(rowsize[Arow[i]] >= 0);
    ARval[pos] = Avalue[i];
    ARindex[pos] = Acol[i];
  }
}

HPresolve::Result HPresolve::doubletonEq(HighsPostsolveStack& postsolve_stack,
                                         HighsInt row,
                                         HighsPostsolveStack::RowType rowType) {
  assert(analysis_.allow_rule_[kPresolveRuleDoubletonEquation]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleDoubletonEquation);
  assert(!rowDeleted[row]);
  assert(rowsize[row] == 2);
  assert(isEquation(row));

  // printf("doubleton equation: ");
  // debugPrintRow(row);
  HighsInt nzPos1 = rowroot[row];
  HighsInt nzPos2 = ARright[nzPos1] != -1 ? ARright[nzPos1] : ARleft[nzPos1];

  auto colAtPos1Better = [&]() {
    if (model->integrality_[Acol[nzPos1]] == HighsVarType::kInteger) {
      if (model->integrality_[Acol[nzPos2]] == HighsVarType::kInteger) {
        // both columns integer. For substitution choose smaller absolute
        // coefficient value, or sparser column if values are equal
        if (std::fabs(Avalue[nzPos1]) <
            std::fabs(Avalue[nzPos2]) - options->small_matrix_value) {
          return true;
        } else if (std::fabs(Avalue[nzPos2]) <
                   std::fabs(Avalue[nzPos1]) - options->small_matrix_value) {
          return false;
        } else if (colsize[Acol[nzPos1]] < colsize[Acol[nzPos2]]) {
          return true;
        } else {
          return false;
        }
      } else {
        // one col is integral, substitute the continuous one
        return false;
      }
    } else {
      if (model->integrality_[Acol[nzPos2]] == HighsVarType::kInteger) {
        // one col is integral, substitute the continuous one
        return true;
      } else {
        // both columns continuous the one with a larger absolute coefficient
        // value if the difference is more than factor 2, and otherwise the one
        // with fewer nonzeros if those are equal
        HighsInt col1Size = colsize[Acol[nzPos1]];
        if (col1Size == 1)
          return true;
        else {
          HighsInt col2Size = colsize[Acol[nzPos2]];
          if (col2Size == 1)
            return false;
          else {
            double abs1Val = std::fabs(Avalue[nzPos1]);
            double abs2Val = std::fabs(Avalue[nzPos2]);
            if (col1Size != col2Size &&
                std::max(abs1Val, abs2Val) <= 2.0 * std::min(abs1Val, abs2Val))
              return (col1Size < col2Size);
            else if (abs1Val > abs2Val)
              return true;
            else
              return false;
          }
        }
      }
    }
  };

  HighsInt substcol;
  HighsInt staycol;
  double substcoef;
  double staycoef;

  if (colAtPos1Better()) {
    substcol = Acol[nzPos1];
    staycol = Acol[nzPos2];

    substcoef = Avalue[nzPos1];
    staycoef = Avalue[nzPos2];
  } else {
    substcol = Acol[nzPos2];
    staycol = Acol[nzPos1];

    substcoef = Avalue[nzPos2];
    staycoef = Avalue[nzPos1];
  }

  // Never substitute out a complementarity-pair column.  Prefer substituting
  // the other column; if both are pair members, skip this reduction.
  if (isComplMember(substcol)) {
    if (isComplMember(staycol)) return Result::kOk;
    std::swap(substcol, staycol);
    std::swap(substcoef, staycoef);
  }

  // Protecting a pair member can reverse the choice above to eliminate the
  // integer column instead of the continuous one. The remaining continuous
  // variable cannot carry that integer restriction: its LP bounds alone would
  // admit fractional values when postsolve reconstructs the eliminated column.
  if (model->integrality_[substcol] == HighsVarType::kInteger &&
      model->integrality_[staycol] != HighsVarType::kInteger)
    return Result::kOk;

  double rhs = model->row_upper_[row];
  if (model->integrality_[substcol] == HighsVarType::kInteger &&
      model->integrality_[staycol] == HighsVarType::kInteger) {
    // check integrality conditions
    double roundCoef = std::round(staycoef / substcoef) * substcoef;
    if (std::fabs(roundCoef - staycoef) > options->small_matrix_value)
      return Result::kOk;
    staycoef = roundCoef;
    double roundRhs = std::round(rhs / substcoef) * substcoef;
    if (std::fabs(rhs - roundRhs) > primal_feastol)
      return Result::kPrimalInfeasible;
    rhs = roundRhs;
  }

  double oldStayLower = model->col_lower_[staycol];
  double oldStayUpper = model->col_upper_[staycol];
  double substLower = model->col_lower_[substcol];
  double substUpper = model->col_upper_[substcol];

  double stayImplLower;
  double stayImplUpper;
  if (std::signbit(substcoef) != std::signbit(staycoef)) {
    // coefficients have the opposite sign, therefore the implied lower bound of
    // the stay column is computed from the lower bound of the substituted
    // column:
    // staycol * staycoef + substcol * substcoef = rhs
    // staycol = (rhs - substcol * substcoef) / staycoef
    // staycol >= rhs / staycoef + lower(-substcoef/staycoef * substcol)
    // lower(-substcoef/staycoef * substcol) is (-substcoef/staycoef) *
    // substLower if (-substcoef/staycoef) is positive, i.e. if the coefficients
    // have opposite sign
    stayImplLower = substLower == -kHighsInf
                        ? -kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substLower) /
                                              staycoef);
    stayImplUpper = substUpper == kHighsInf
                        ? kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substUpper) /
                                              staycoef);
  } else {
    stayImplLower = substUpper == kHighsInf
                        ? -kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substUpper) /
                                              staycoef);
    stayImplUpper = substLower == -kHighsInf
                        ? kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substLower) /
                                              staycoef);
  }

  // possibly tighten bounds of the column that stays
  bool lowerTightened = stayImplLower > oldStayLower + primal_feastol;
  if (lowerTightened)
    HPRESOLVE_CHECKED_CALL(changeColLower(staycol, stayImplLower));

  bool upperTightened = stayImplUpper < oldStayUpper - primal_feastol;
  if (upperTightened)
    HPRESOLVE_CHECKED_CALL(changeColUpper(staycol, stayImplUpper));

  postsolve_stack.doubletonEquation(
      row, substcol, staycol, substcoef, staycoef, rhs, substLower, substUpper,
      model->col_cost_[substcol], lowerTightened, upperTightened, rowType,
      getColumnVector(substcol));

  // finally modify matrix
  markColDeleted(substcol);
  removeRow(row);
  substitute(substcol, staycol, rhs / substcoef, -staycoef / substcoef);

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDoubletonEquation);

  // since a column was deleted we might have new row singletons which we
  // immediately remove
  HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::singletonRow(HighsPostsolveStack& postsolve_stack,
                                          HighsInt row) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleSingletonRow);
  assert(!rowDeleted[row]);
  assert(rowsize[row] == 1);

  // the tree of nonzeros of this row should just contain the single nonzero
  HighsInt nzPos = rowroot[row];
  assert(nzPos != -1);
  // nonzero should have the row in the row array
  assert(Arow[nzPos] == row);
  // tree with one element should not have children
  assert(ARleft[nzPos] == -1);
  assert(ARright[nzPos] == -1);

  HighsInt col = Acol[nzPos];
  double val = Avalue[nzPos];

  // printf("singleton row\n");
  // debugPrintRow(row);
  // delete row singleton nonzero directly, we have all information that we need
  // in local variables
  markRowDeleted(row);
  unlink(nzPos);

  // check for simple
  if (val > 0) {
    if (model->col_upper_[col] * val <=
            model->row_upper_[row] + primal_feastol &&
        model->col_lower_[col] * val >=
            model->row_lower_[row] - primal_feastol) {
      postsolve_stack.redundantRow(row);
      analysis_.logging_on_ = logging_on;
      if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
      return checkLimits(postsolve_stack);
    }
  } else {
    if (model->col_lower_[col] * val <=
            model->row_upper_[row] + primal_feastol &&
        model->col_upper_[col] * val >=
            model->row_lower_[row] - primal_feastol) {
      postsolve_stack.redundantRow(row);
      analysis_.logging_on_ = logging_on;
      if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
      return checkLimits(postsolve_stack);
    }
  }

  // zeros should not be linked in the matrix
  assert(std::fabs(val) > options->small_matrix_value);

  double newColUpper = kHighsInf;
  double newColLower = -kHighsInf;
  if (val > 0) {
    if (model->row_upper_[row] != kHighsInf)
      newColUpper = model->row_upper_[row] / val;
    if (model->row_lower_[row] != -kHighsInf)
      newColLower = model->row_lower_[row] / val;
  } else {
    if (model->row_upper_[row] != kHighsInf)
      newColLower = model->row_upper_[row] / val;
    if (model->row_lower_[row] != -kHighsInf)
      newColUpper = model->row_lower_[row] / val;
  }

  // use either the primal feasibility tolerance for the bound constraint or
  // for the singleton row including scaling, whichever is tighter.
  const double boundTol =
      std::max(primal_feastol / std::max(1.0, std::fabs(val)),
               std::numeric_limits<double>::epsilon());
  const bool isIntegral = model->integrality_[col] != HighsVarType::kContinuous;

  bool lowerTightened = newColLower > model->col_lower_[col] + boundTol;
  bool upperTightened = newColUpper < model->col_upper_[col] - boundTol;

  double lb, ub;
  if (lowerTightened) {
    if (isIntegral) newColLower = std::ceil(newColLower - boundTol);
    lb = newColLower;
  } else
    lb = model->col_lower_[col];

  if (upperTightened) {
    if (isIntegral) newColUpper = std::floor(newColUpper + boundTol);
    ub = newColUpper;
  } else
    ub = model->col_upper_[col];

  // printf("old bounds [%.15g,%.15g], new bounds [%.15g,%.15g] ... ",
  //        model->col_lower_[col], model->col_upper_[col], lb, ub);
  // check whether the bounds are equal in tolerances
  if (ub <= lb + primal_feastol) {
    // bounds could be infeasible or equal in tolerances, first check infeasible
    if (ub < lb - primal_feastol) return Result::kPrimalInfeasible;

    // bounds are equal in tolerances, if they have a slight infeasibility below
    // those tolerances or they have a slight numerical distance which changes
    // the largest contribution below feasibility tolerance then we can safely
    // set the bound to one of the values. To heuristically get rid of numerical
    // errors we choose the bound that was not tightened, or the midpoint if
    // both where tightened.
    if (ub < lb || (ub > lb && (ub - lb) * std::max(std::fabs(val),
                                                    getMaxAbsColVal(col)) <=
                                   primal_feastol)) {
      if (lowerTightened && upperTightened) {
        ub = 0.5 * (ub + lb);
        lb = ub;
        lowerTightened = lb > model->col_lower_[col];
        upperTightened = ub < model->col_upper_[col];
      } else if (lowerTightened) {
        lb = ub;
        lowerTightened = lb > model->col_lower_[col];
      } else {
        ub = lb;
        upperTightened = ub < model->col_upper_[col];
      }
    }
  }

  // printf("final bounds: [%.15g,%.15g]\n", lb, ub);

  postsolve_stack.singletonRow(row, col, val, lowerTightened, upperTightened);

  // just update bounds (and row activities)
  if (lowerTightened) HPRESOLVE_CHECKED_CALL(changeColLower(col, lb));
  // update bounds, or remove as fixed column directly
  if (ub == lb) {
    postsolve_stack.removedFixedCol(col, lb, model->col_cost_[col],
                                    getColumnVector(col));
    removeFixedCol(col);
  } else if (upperTightened)
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, ub));

  if (!colDeleted[col] && colsize[col] == 0) {
    Result result = emptyCol(postsolve_stack, col);
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
    return result;
  }
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::singletonCol(HighsPostsolveStack& postsolve_stack,
                                          HighsInt col) {
  assert(colsize[col] == 1);
  assert(!colDeleted[col]);
  HighsInt nzPos = colhead[col];
  HighsInt row = Arow[nzPos];
  double colCoef = Avalue[nzPos];

  if (rowsize[row] == 1) {
    // Same guard as rowPresolve's size-1 dispatch: a complementarity
    // row must not be collapsed into a column bound.  This path bypasses
    // that dispatch, and the collapse goes through markRowDeleted, which --
    // unlike removeRow -- records no complRowDeletedResolved verdict, so the
    // pair would be dropped silently without even the relaxation warning.
    if (!isComplRow(row)) {
      HPRESOLVE_CHECKED_CALL(singletonRow(postsolve_stack, row););

      if (!colDeleted[col]) {
        assert(colsize[col] == 0);
        return emptyCol(postsolve_stack, col);
      }
      return Result::kOk;
    }
    return Result::kOk;
  }

  // detect strong / weak domination
  HPRESOLVE_CHECKED_CALL(detectDominatedCol(postsolve_stack, col, false));
  if (colDeleted[col]) return Result::kOk;

  // check if variable is implied integer
  if (mipsolver != nullptr)
    HPRESOLVE_CHECKED_CALL(
        static_cast<Result>(convertImpliedInteger(col, row)));

  // dual fixing
  HPRESOLVE_CHECKED_CALL(dualFixing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // singleton column stuffing
  HPRESOLVE_CHECKED_CALL(singletonColStuffing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // update column implied bounds
  HPRESOLVE_CHECKED_CALL(updateColImpliedBounds(row, col, colCoef));

  // update row dual implied bounds
  if (model->integrality_[col] != HighsVarType::kInteger)
    updateRowDualImpliedBounds(row, col, colCoef);

  // now check if column is implied free within an equation and substitute the
  // column if that is the case.  Never substitute out a complementarity-pair
  // column, nor use a complementarity row as the pivot row (it would be
  // removed): both must survive presolve.
  // Under complementarity, substitution is allowed only through an equation
  // row (exact Gaussian elimination, feasible-set-preserving).  For a
  // non-equation row, isDualImpliedFree rests on implied row-dual bounds
  // derived from the leader objective -- a dual reduction, unsound when
  // complementarity is enforced outside the LP relaxation.  See
  // hasComplementarity().
  if (isDualImpliedFree(row) && isImpliedFree(col) && !isComplMember(col) &&
      !isComplRow(row) && (isEquation(row) || !dualReductionsBanned()) &&
      analysis_.allow_rule_[kPresolveRuleFreeColSubstitution]) {
    if (model->integrality_[col] == HighsVarType::kInteger) {
      StatusResult impliedIntegral = isImpliedIntegral(col);
      HPRESOLVE_CHECKED_CALL(static_cast<Result>(impliedIntegral));
      if (!impliedIntegral) return Result::kOk;
    }
    const bool logging_on = analysis_.logging_on_;

    if (logging_on)
      analysis_.startPresolveRuleLog(kPresolveRuleFreeColSubstitution);

    // todo, store which side of an implied free dual variable needs to be used
    // for substitution
    storeRow(row);

    substituteFreeCol(postsolve_stack, row, col);

    analysis_.logging_on_ = logging_on;
    if (logging_on)
      analysis_.stopPresolveRuleLog(kPresolveRuleFreeColSubstitution);
    return checkLimits(postsolve_stack);
  }

  // todo: check for zero cost singleton and remove
  return Result::kOk;
}

void HPresolve::substituteFreeCol(HighsPostsolveStack& postsolve_stack,
                                  HighsInt row, HighsInt col,
                                  bool relaxRowDualBounds) {
  assert(!rowDeleted[row]);
  assert(!colDeleted[col]);
  assert(isDualImpliedFree(row));
  assert(isImpliedFree(col));

  HighsPostsolveStack::RowType rowType;
  double rhs;
  dualImpliedFreeGetRhsAndRowType(row, rhs, rowType, relaxRowDualBounds);

  postsolve_stack.freeColSubstitution(row, col, rhs, model->col_cost_[col],
                                      rowType, getStoredRow(),
                                      getColumnVector(col));

  // todo, check integrality of coefficients and allow this
  substitute(row, col, rhs);
}

HPresolve::Result HPresolve::rowPresolve(HighsPostsolveStack& postsolve_stack,
                                         HighsInt row) {
  assert(!rowDeleted[row]);

  const bool logging_on = analysis_.logging_on_;

  auto checkRowPrimalInfeasible = [&](HighsInt row) {
    if (impliedRowBounds.getSumLower(row) >
            model->row_upper_[row] + primal_feastol ||
        impliedRowBounds.getSumUpper(row) <
            model->row_lower_[row] - primal_feastol)
      return Result::kPrimalInfeasible;
    return Result::kOk;
  };

  // An implied row dual bound that the row's sides cannot carry shows that
  // the LP relaxation is dual infeasible. This is a statement about the LP
  // relaxation, which is not the problem being solved under complementarity
  // (see hasComplementarity()), so it is only drawn where dual reductions
  // are allowed.
  auto checkRowDualInfeasible = [&](HighsInt row) {
    if (dualReductionsBanned()) return Result::kOk;
    if ((implRowDualLower[row] > options->dual_feasibility_tolerance &&
         model->row_lower_[row] == -kHighsInf) ||
        (implRowDualUpper[row] < -options->dual_feasibility_tolerance &&
         model->row_upper_[row] == kHighsInf))
      return Result::kDualInfeasible;
    return Result::kOk;
  };

  auto checkRowRedundant = [&](HighsInt row) {
    if (isRedundant(row)) {
      // A complementarity row may be removed only once its dual is fixed to
      // zero (complementarityBoundTighten does this when the row is provably
      // non-binding); dropping the pair is then correct.  Otherwise the row
      // can still bind (dual free) and must be kept for branching.  This
      // guard must live HERE, inside the lambda: rowPresolve re-checks
      // redundancy after bound tightening at several later points, and an
      // unguarded call there silently deletes the row while its dual roams
      // free -- the pair is then dropped in remapComplementarityPairs and
      // the model is relaxed (observed as a false optimum on restart).
      if (complDeletionRelaxesModel(row)) return Result::kOk;
      // row is redundant
      int presolveRule =
          rowsize[row] != 0 ? kPresolveRuleRedundantRow : kPresolveRuleEmptyRow;
      if (logging_on) analysis_.startPresolveRuleLog(presolveRule);
      postsolve_stack.redundantRow(row);
      removeRow(row);
      analysis_.logging_on_ = logging_on;
      if (logging_on) analysis_.stopPresolveRuleLog(presolveRule);
      return checkLimits(postsolve_stack);
    }
    return Result::kOk;
  };

  // printf("row presolve: ");
  // debugPrintRow(row);

  // check for primal infeasibility
  HPRESOLVE_CHECKED_CALL(checkRowPrimalInfeasible(row));

  // check for dual infeasibility
  HPRESOLVE_CHECKED_CALL(checkRowDualInfeasible(row));

  // handle special cases directly via a call to the specialized procedure
  switch (rowsize[row]) {
    default:
      break;
    case 1:
      // A complementarity row must survive (it is branched on); do not collapse
      // a singleton complementarity row into a bound.
      if (!isComplRow(row)) return singletonRow(postsolve_stack, row);
      break;
  }

  // Check for redundancy (checkRowRedundant itself keeps complementarity
  // rows alive until their dual is fixed to zero).
  HPRESOLVE_CHECKED_CALL(checkRowRedundant(row));
  if (rowDeleted[row]) return Result::kOk;

  if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {
    // check if setting variable to opposite bound (with respect to bound used
    // in calculation of bounds on row activity) makes row infeasible.
    // this is a special case of bound tightening, but only performed once for
    // binary variables here (see Suhl, Szymanski: Supernode processing of
    // mixed-integer models. Comput. Optim. Appl. 3(4): 317-331 (1994)).

    for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
      // get column index and coefficient
      HighsInt col = nonzero.index();
      double val = nonzero.value();

      // skip continuous variables and non-binary variables
      if (model->integrality_[col] == HighsVarType::kContinuous ||
          model->col_upper_[col] != model->col_lower_[col] + 1.0)
        continue;

      // lambda for computing offset
      auto computeOffset = [&](HighsInt col, double val) {
        return std::abs(val) *
               (static_cast<HighsCDouble>(model->col_upper_[col]) -
                static_cast<HighsCDouble>(model->col_lower_[col]));
      };

      auto degree1Tests = [&](HighsInt col, double val, HighsInt direction,
                              double rowActivityBound, double rowBound) {
        // return if row is still feasible
        if (direction * rowActivityBound >=
            direction * rowBound - primal_feastol)
          return Result::kOk;

        // tighten bound
        if (direction * val > 0)
          HPRESOLVE_CHECKED_CALL(
              changeColLower(col, model->col_lower_[col] + 1.0));
        else
          HPRESOLVE_CHECKED_CALL(
              changeColUpper(col, model->col_upper_[col] - 1.0));
        return Result::kOk;
      };

      // perform tests
      HPRESOLVE_CHECKED_CALL(degree1Tests(
          col, val, HighsInt{1},
          impliedRowBounds.getSumUpperOrig(row, -computeOffset(col, val)),
          model->row_lower_[row]));
      HPRESOLVE_CHECKED_CALL(degree1Tests(
          col, val, HighsInt{-1},
          impliedRowBounds.getSumLowerOrig(row, computeOffset(col, val)),
          model->row_upper_[row]));
    }
  }

  // check for redundancy again
  HPRESOLVE_CHECKED_CALL(checkRowRedundant(row));
  if (rowDeleted[row]) return Result::kOk;

  auto checkRedundantBounds = [&](HighsInt col, HighsInt row) {
    // check if column singleton has redundant bounds
    assert(model->col_cost_[col] != 0.0);
    if (colsize[col] != 1) return Result::kOk;
    if (model->col_cost_[col] > 0) {
      assert(model->col_lower_[col] == -kHighsInf || !isLowerImplied(col) ||
             colLowerSource[col] == row);
      if (model->col_lower_[col] > implColLower[col] - primal_feastol)
        HPRESOLVE_CHECKED_CALL(changeColLower(col, -kHighsInf));
    } else {
      assert(model->col_upper_[col] == kHighsInf || !isUpperImplied(col) ||
             colUpperSource[col] == row);
      if (model->col_upper_[col] < implColUpper[col] + primal_feastol)
        HPRESOLVE_CHECKED_CALL(changeColUpper(col, kHighsInf));
    }
    return Result::kOk;
  };

  // Store original bounds
  double origRowUpper = model->row_upper_[row];
  double origRowLower = model->row_lower_[row];

  // The implied-equation conversion is a DUAL reduction: isImpliedEquationAt-
  // Lower/Upper read implRowDualLower/Upper, i.e. bounds derived from LP dual
  // feasibility, and conclude by complementary slackness of the RELAXATION
  // that the row must be tight.  With complementarity pairs the LP relaxation
  // is not the problem being solved, so forcing the row to an equality can
  // cut off the solution we need -- the same class HPresolve.h documents as
  // unsound ("dual-implied bound tightening").  Gated on hasComplementarity()
  // rather than isComplRow(row): the argument rests on the LP optimum, so it
  // is invalid for ANY row of such a model, not only rows carrying a pair.
  // (sibling-site catalog + measurements: docs/internal/misc.md)
  if (!isEquation(row) && !dualReductionsBanned()) {
    if (isImpliedEquationAtLower(row)) {
      // Convert to equality constraint (note that currently postsolve will not
      // know about this conversion)
      // save the source before the reset below can clear it
      HighsInt dualLowerSourceCol = rowDualLowerSource[row];
      model->row_upper_[row] = model->row_lower_[row];
      // Since row upper bound is now finite, lower bound on row dual is
      // -kHighsInf, and implied row dual bounds derived through the columns
      // of this row may be too tight
      changeRowDualLower(row, -kHighsInf);
      resetRowDualImpliedBoundsDerivedFromRowCols(row);
      if (mipsolver == nullptr)
        HPRESOLVE_CHECKED_CALL(checkRedundantBounds(dualLowerSourceCol, row));
    } else if (isImpliedEquationAtUpper(row)) {
      // Convert to equality constraint (note that currently postsolve will not
      // know about this conversion)
      // save the source before the reset below can clear it
      HighsInt dualUpperSourceCol = rowDualUpperSource[row];
      model->row_lower_[row] = model->row_upper_[row];
      // Since row lower bound is now finite, upper bound on row dual is
      // kHighsInf, and implied row dual bounds derived through the columns
      // of this row may be too tight
      changeRowDualUpper(row, kHighsInf);
      resetRowDualImpliedBoundsDerivedFromRowCols(row);
      if (mipsolver == nullptr)
        HPRESOLVE_CHECKED_CALL(checkRedundantBounds(dualUpperSourceCol, row));
    }
  }

  // Get row bounds
  double rowUpper = model->row_upper_[row];
  double rowLower = model->row_lower_[row];

  // Handle doubleton equations
  if (rowsize[row] == 2 && rowLower == rowUpper &&
      analysis_.allow_rule_[kPresolveRuleDoubletonEquation]) {
    HighsPostsolveStack::RowType rowType;
    if (origRowLower == origRowUpper) {
      rowType = HighsPostsolveStack::RowType::kEq;
    } else if (origRowUpper != kHighsInf) {
      rowType = HighsPostsolveStack::RowType::kLeq;
    } else {
      assert(origRowLower != -kHighsInf);
      rowType = HighsPostsolveStack::RowType::kGeq;
    }
    return doubletonEq(postsolve_stack, row, rowType);
  }

  // todo: do additional single row presolve for mip here. It may assume a
  // non-redundant and non-infeasible row when considering variable and implied
  // bounds
  if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {
    if (rowLower == rowUpper) {
      // equation
      double impliedRowLower = impliedRowBounds.getSumLower(row);
      double impliedRowUpper = impliedRowBounds.getSumUpper(row);
      // see section 3.6 "Simple probing on a single equation", Achterberg et
      // al., Presolve Reductions in Mixed Integer Programming, INFORMS Journal
      // on Computing 32(2):473-506.
      // Simple probing substitutes EVERY non-binary column of the row away
      // and removes the row.  A complementarity pair member must survive
      // presolve (substitute() only asserts, so a release build would
      // silently corrupt the pair), and a complementarity row must not be
      // removed by this path.
      bool touchesComplementarity = isComplRow(row);
      if (!touchesComplementarity && hasComplementarity()) {
        storeRow(row);
        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          if (isComplMember(nonz.index())) {
            touchesComplementarity = true;
            break;
          }
        }
      }
      if (!touchesComplementarity && impliedRowLower != -kHighsInf &&
          impliedRowUpper != kHighsInf &&
          std::abs(impliedRowLower + impliedRowUpper - 2 * rowUpper) <=
              options->small_matrix_value) {
        // simple probing on equation case
        HighsInt binCol = -1;
        double binCoef = std::abs(impliedRowUpper - rowUpper);
        // store row
        storeRow(row);
        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          if (std::abs(std::abs(nonz.value()) - binCoef) <=
                  options->small_matrix_value &&
              model->integrality_[nonz.index()] == HighsVarType::kInteger &&
              std::abs(model->col_upper_[nonz.index()] -
                       model->col_lower_[nonz.index()] - 1.0) <=
                  primal_feastol) {
            // found a binary variable that implies all other variables to be
            // fixed when it sits at one of its bounds therefore we can
            // substitute all other variables in the row
            binCol = nonz.index();
            // store the binary coefficient with its actual sign
            binCoef = nonz.value();
            break;
          }
        }

        if (binCol != -1) {
          // found binary column for substituting all other columns
          // printf("simple probing case on row of size %" HIGHSINT_FORMAT
          // "\n", rowsize[row]);

          // Snapshot bounds as they may change when removing or substituting
          // a column, which would make future substitutions invalid
          std::vector<std::pair<double, double>> implVarSnapshot;
          implVarSnapshot.reserve(rowpositions.size());
          for (HighsInt rowiter : rowpositions) {
            HighsInt col = Acol[rowiter];
            implVarSnapshot.emplace_back(
                impliedRowBounds.getImplVarLower(row, col),
                impliedRowBounds.getImplVarUpper(row, col));
          }

          // iterate over non-zero positions instead of iterating over the
          // HighsMatrixSlice (provided by HPresolve::getStoredRow) because the
          // latter contains pointers to Acol and Avalue that may be invalidated
          // if these vectors are reallocated (see std::vector::push_back
          // performed in HPresolve::addToMatrix).
          for (size_t i = 0; i < rowpositions.size(); ++i) {
            HighsInt rowiter = rowpositions[i];
            HighsInt col = Acol[rowiter];
            assert(Arow[rowiter] == row);

            // skip binary column
            if (col == binCol) continue;

            // get column lower and upper bounds used to compute bounds on row
            // activities
            double col_lower = implVarSnapshot[i].first;
            double col_upper = implVarSnapshot[i].second;
            assert(col_lower != -kHighsInf);
            assert(col_upper != kHighsInf);

            if (model->col_lower_[col] == model->col_upper_[col]) {
              postsolve_stack.removedFixedCol(col, model->col_lower_[col], 0.0,
                                              HighsEmptySlice());
              removeFixedCol(col);
              continue;
            }

            auto remDoubletonEq = [&](HighsInt col, HighsInt binCol,
                                      HighsInt direction, double lower,
                                      double upper) {
              double bound = direction >= 0 ? upper : lower;
              double scale = direction * (lower - upper);
              double offset = bound - model->col_lower_[binCol] * scale;
              postsolve_stack.doubletonEquation(
                  -1, col, binCol, 1.0, -scale, offset, lower, upper, 0.0,
                  false, false, HighsPostsolveStack::RowType::kEq,
                  HighsEmptySlice());
              substitute(col, binCol, offset, scale);
            };

            // 1. binary coefficient is positive:
            // setting the binary to its upper bound
            // increases the minimal activity to be equal to the row upper
            // bound and therefore all other variables are fixed to the
            // bound that contributes to the rows minimal activity, i.e. the
            // lower bound for a positive coefficient
            // This case yields the following implications:
            // binCol = ub -> nonzCol = lb
            // binCol = lb -> nonzCol = ub
            // as linear equation:
            // nonzCol = colUb - (colUb - colLb)(binCol - binLb)
            // nonzCol = colUb + binLb * (colUb - colLb) - (colUb - colLb) *
            // binCol
            // 2. the opposite case yields the following implications:
            // binCol = lb -> nonzCol = lb
            // binCol = ub -> nonzCol = ub
            // as linear equation:
            // nonzCol = colLb + (colUb - colLb)(binCol - binLb)
            // nonzCol =
            //    colLb - binLb*(colUb - colLb) + (colUb - colLb)*binCol
            remDoubletonEq(
                col, binCol,
                std::signbit(binCoef) == std::signbit(Avalue[rowiter])
                    ? HighsInt{1}
                    : HighsInt{-1},
                col_lower, col_upper);
          }

          removeRow(row);
          HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
          return removeRowSingletons(postsolve_stack);
        }
      }

      if (rowsizeInteger[row] + rowsizeImplInt[row] >= rowsize[row] - 1) {
        HighsInt continuousCol = -1;
        double continuousCoef = 0.0;
        std::vector<double> rowCoefsInt;
        rowCoefsInt.reserve(rowsize[row]);
        storeRow(row);

        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          if (model->integrality_[nonz.index()] == HighsVarType::kContinuous) {
            assert(continuousCoef == 0.0);
            continuousCoef = nonz.value();
            continuousCol = nonz.index();
            continue;
          }

          rowCoefsInt.push_back(nonz.value());
        }

        if (continuousCoef != 0.0) {
          rowCoefsInt.push_back(rowUpper);

          double intScale = HighsIntegers::integralScale(
              rowCoefsInt, options->small_matrix_value,
              options->small_matrix_value);

          if (intScale != 0 && intScale <= 1e3 &&
              // bound-aware pair primal: its reference bound is a snapshot
              // in the column's original units; a pure scaling would
              // silently invalidate it (see scaleMIP)
              !(continuousCol < (HighsInt)colBoundPairPrimal.size() &&
                colBoundPairPrimal[continuousCol])) {
            double scale = 1.0 / std::abs(continuousCoef * intScale);
            if (scale != 1.0) {
              // printf(
              //     "transform continuous column x to implicit integer z with x
              //     "
              //     "= %g * z\n",
              //     scale);
              HPRESOLVE_CHECKED_CALL(
                  transformColumn(postsolve_stack, continuousCol, scale, 0.0));

              HPRESOLVE_CHECKED_CALL(static_cast<Result>(
                  convertImpliedInteger(continuousCol, -1, true)));

              if (intScale != 1.0) scaleStoredRow(row, intScale, true);
            }
          }
        } else {
          double intScale = HighsIntegers::integralScale(
              rowCoefsInt, options->small_matrix_value,
              options->small_matrix_value);

          if (intScale != 0.0 && intScale <= 1e3) {
            double rhs = rowUpper * intScale;
            if (fractionality(rhs) > primal_feastol)
              return Result::kPrimalInfeasible;

            rhs = std::round(rhs);

            HighsInt x1Cand = -1;
            int64_t d = 0;

            for (HighsInt i = 0; i < static_cast<HighsInt>(rowpositions.size());
                 ++i) {
              int64_t newgcd =
                  d == 0 ? int64_t(std::abs(
                               std::round(intScale * Avalue[rowpositions[i]])))
                         : HighsIntegers::gcd(
                               std::abs(std::round(intScale *
                                                   Avalue[rowpositions[i]])),
                               d);
              if (newgcd == 1) {
                // adding this variable would set the gcd to 1, therefore it
                // must be our candidate x1 for substitution. If another
                // candidate already exists no reduction is possible except for
                // scaling the equation
                if (x1Cand != -1) {
                  x1Cand = -1;
                  break;
                }
                x1Cand = i;
              } else {
                d = newgcd;
              }
            }

            if (x1Cand != -1) {
              HighsInt x1Pos = rowpositions[x1Cand];
              HighsInt x1 = Acol[x1Pos];
              double rhs2 = rhs / static_cast<double>(d);
              if (fractionality(rhs2) <= mipsolver->mipdata_->epsilon) {
                // the right hand side is integral, so we can substitute
                // x1 = d * z

                // printf(
                //    "substitute integral column x with integral column z with
                //    " "x = %ld * z\n", d);
                HPRESOLVE_CHECKED_CALL(
                    transformColumn(postsolve_stack, x1, d, 0.0));
              } else {
                // we can substitute x1 = d * z + b, with b = a1^-1 rhs (mod d)

                // first compute the modular multiplicative inverse of a1^-1
                // (mod d) of a1
                int64_t a1 = std::round(intScale * Avalue[x1Pos]);
                a1 = HighsIntegers::mod(a1, d);
                int64_t a1Inverse = HighsIntegers::modularInverse(a1, d);

                // now compute b = a1^-1 rhs (mod d)
                double b =
                    HighsIntegers::mod(a1Inverse * rhs, static_cast<double>(d));

                // printf(
                //     "substitute integral column x with integral column z with
                //     " "x = %ld * z + %g\n", d, b);

                // before we substitute, we check whether the resulting variable
                // z is fixed after rounding its new bounds. If that is the case
                // we directly fix x1 instead of first substituting with d * z +
                // b.
                double zLower = std::ceil((model->col_lower_[x1] - b) /
                                              static_cast<double>(d) -
                                          primal_feastol);
                double zUpper = std::floor((model->col_upper_[x1] - b) /
                                               static_cast<double>(d) +
                                           primal_feastol);

                if (zLower == zUpper) {
                  // Rounded bounds are equal
                  //
                  // Adjust bounds if variable is fixed to a value in between
                  // its bounds
                  double fixVal = zLower * d + b;
                  assert(fixVal > model->col_lower_[x1] - primal_feastol);
                  assert(fixVal < model->col_upper_[x1] + primal_feastol);
                  // change bounds
                  HPRESOLVE_CHECKED_CALL(changeColBounds(x1, fixVal, fixVal));
                  // remove column
                  postsolve_stack.removedFixedCol(
                      x1, fixVal, model->col_cost_[x1], getColumnVector(x1));
                  removeFixedCol(x1);
                  rowpositions.erase(rowpositions.begin() + x1Cand);
                } else {
                  HPRESOLVE_CHECKED_CALL(
                      transformColumn(postsolve_stack, x1, d, b));
                }
              }

              intScale /= d;
            }

            if (intScale != 1.0) scaleStoredRow(row, intScale, true);
          }
        }
      }
    } else {
      // inequality or ranged row, first store row positions
      storeRow(row);

      if (rowsize[row] == rowsizeInteger[row] + rowsizeImplInt[row]) {
        std::vector<double> rowCoefs;
        std::vector<HighsInt> rowIndex;
        rowCoefs.reserve(rowsize[row]);
        rowIndex.reserve(rowsize[row]);

        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          assert(nonz.value() != 0.0);
          rowCoefs.push_back(nonz.value());
          rowIndex.push_back(nonz.index());
        }

        double intScale = HighsIntegers::integralScale(
            rowCoefs,
            model->row_lower_[row] == -kHighsInf ? primal_feastol
                                                 : options->small_matrix_value,
            model->row_upper_[row] == kHighsInf ? primal_feastol
                                                : options->small_matrix_value);

        auto roundRhs = [&](HighsCDouble rhs, HighsCDouble& roundedRhs,
                            HighsCDouble& fractionRhs, double minRhsTightening,
                            bool& rhsTightened, HighsInt direction) {
          // round rhs
          roundedRhs = direction * floor(direction * rhs + primal_feastol);
          // compute fractional part
          fractionRhs = direction * (rhs - roundedRhs);
          // check if tightened
          rhsTightened =
              fractionRhs >= minRhsTightening - options->small_matrix_value;
        };

        auto checkScaleRow =
            [&](HighsInt row, HighsCDouble& roundedLhs,
                HighsCDouble& roundedRhs, HighsCDouble& fractionLhs,
                HighsCDouble& fractionRhs, double& minLhsTightening,
                double& minRhsTightening, double& maxVal, bool& lhsTightened,
                bool& rhsTightened, bool& isInfeasible, double intScale) {
              HighsCDouble lhs = model->row_lower_[row];
              HighsCDouble rhs = model->row_upper_[row];
              bool lhsFinite = lhs != -kHighsInf;
              bool rhsFinite = rhs != kHighsInf;
              if (lhsFinite) lhs = lhs * intScale;
              if (rhsFinite) rhs = rhs * intScale;
              roundedLhs = -kHighsInf;
              roundedRhs = kHighsInf;
              fractionLhs = 0.0;
              fractionRhs = 0.0;
              minRhsTightening = 0.0;
              minLhsTightening = 0.0;
              maxVal = 0.0;
              lhsTightened = false;
              rhsTightened = false;
              isInfeasible = false;
              for (size_t i = 0; i < rowCoefs.size(); ++i) {
                // computed scaled coefficient
                HighsCDouble scaleCoef =
                    static_cast<HighsCDouble>(rowCoefs[i]) * intScale;
                // round to the nearest integer
                HighsCDouble intCoef = floor(scaleCoef + 0.5);
                // compute difference
                HighsCDouble coefDelta = intCoef - scaleCoef;
                // store integral coefficient and maximum absolute value
                rowCoefs[i] = static_cast<double>(intCoef);
                maxVal = std::max(std::abs(rowCoefs[i]), maxVal);
                // get column upper bound
                double ub = model->col_upper_[rowIndex[i]];
                if (coefDelta < -options->small_matrix_value) {
                  // for the >= side of the constraint a smaller coefficient is
                  // stronger: Therefore we relax the left hand side using the
                  // bound constraint, if the bound is infinite, abort
                  if (lhsFinite) {
                    if (ub == kHighsInf) return false;
                    lhs += ub * coefDelta;
                  }
                  minRhsTightening = std::max(-static_cast<double>(coefDelta),
                                              minRhsTightening);
                } else if (coefDelta > options->small_matrix_value) {
                  if (rhsFinite) {
                    if (ub == kHighsInf) return false;
                    rhs += ub * coefDelta;
                  }
                  // the coefficient was relaxed regarding the rows lower bound.
                  // Therefore the lower bound should be tightened by at least
                  // this amount for the scaled constraint to dominate the
                  // unscaled constraint be rounded by at least this value
                  minLhsTightening = std::max(static_cast<double>(coefDelta),
                                              minLhsTightening);
                }
              }
              // round left-hand and right-hand sides
              if (lhsFinite)
                roundRhs(lhs, roundedLhs, fractionLhs, minLhsTightening,
                         lhsTightened, HighsInt{-1});
              if (rhsFinite)
                roundRhs(rhs, roundedRhs, fractionRhs, minRhsTightening,
                         rhsTightened, HighsInt{1});
              // check for infeasibility
              isInfeasible =
                  lhsFinite && rhsFinite && roundedRhs < roundedLhs - 0.5;
              return true;
            };

        auto scaleRow = [&](HighsInt row, HighsCDouble roundedLhs,
                            HighsCDouble roundedRhs, double scalar,
                            bool checkDelta) {
          // scale the row
          if (roundedLhs != -kHighsInf)
            model->row_lower_[row] = static_cast<double>(roundedLhs / scalar);
          if (roundedRhs != kHighsInf)
            model->row_upper_[row] = static_cast<double>(roundedRhs / scalar);
          for (size_t i = 0; i < rowCoefs.size(); ++i) {
            double delta = static_cast<double>(
                static_cast<HighsCDouble>(rowCoefs[i]) / scalar -
                Avalue[rowpositions[i]]);
            if (!checkDelta || std::fabs(delta) > options->small_matrix_value)
              addToMatrix(row, rowIndex[i], delta);
          }
        };

        auto scaleRowIntVals = [&](HighsInt row, HighsCDouble roundedLhs,
                                   HighsCDouble roundedRhs, double intScale,
                                   double maxVal) {
          // return if maximum value in scaled row or scalar are too large
          if (maxVal > 1000.0 && intScale > 100.0) return false;
          // the scale value is reasonably small, change the row values to be
          // integral
          scaleRow(row, roundedLhs, roundedRhs, 1.0, false);
          return true;
        };

        if (intScale != 0.0) {
          HighsCDouble roundedLhs;
          HighsCDouble roundedRhs;
          HighsCDouble fractionLhs;
          HighsCDouble fractionRhs;
          double minLhsTightening;
          double minRhsTightening;
          double maxVal;
          bool lhsTightened;
          bool rhsTightened;
          bool isInfeasible;
          if (checkScaleRow(row, roundedLhs, roundedRhs, fractionLhs,
                            fractionRhs, minLhsTightening, minRhsTightening,
                            maxVal, lhsTightened, rhsTightened, isInfeasible,
                            intScale)) {
            // check for infeasibility
            if (isInfeasible) return Result::kPrimalInfeasible;
            // only accept row whose sides were tightened
            bool rangedOrEquationRow = lhsTightened && rhsTightened;
            if (rangedOrEquationRow ||
                (lhsTightened && model->row_upper_[row] == kHighsInf) ||
                (rhsTightened && model->row_lower_[row] == -kHighsInf)) {
              // check if constraint can be scaled to integral values
              if (!scaleRowIntVals(row, roundedLhs, roundedRhs, intScale,
                                   maxVal)) {
                if (rangedOrEquationRow) {
                  // ranged or equation row
                  // scale value is large, just tighten the sides
                  roundedLhs /= intScale;
                  roundedRhs /= intScale;
                  if (roundedRhs < model->row_upper_[row] - primal_feastol)
                    model->row_upper_[row] = static_cast<double>(roundedRhs);
                  if (roundedLhs > model->row_lower_[row] + primal_feastol)
                    model->row_lower_[row] = static_cast<double>(roundedLhs);
                } else if ((rhsTightened &&
                            fractionRhs < minRhsTightening - primal_feastol) ||
                           (lhsTightened &&
                            fractionLhs < minLhsTightening - primal_feastol)) {
                  // <= or >= inequality
                  // scale value is large, so we scale back the altered
                  // constraint the scaled back constraint must be stronger
                  // than the original constraint for this to make sense with
                  // is checked with the condition above
                  scaleRow(row, roundedLhs, roundedRhs, intScale, true);
                }
              }
            }
          }
        } else if (!isRanged(row)) {
          // Chvatal-Gomory strengthening
          // See section 3.4 "Chvatal-Gomory strengthening of inequalities",
          // Achterberg et al., Presolve Reductions in Mixed Integer
          // Programming, INFORMS Journal on Computing 32(2):473-506.
          constexpr double maxDynamism = 1e5;
          std::vector<double> roundedRowCoefs;
          roundedRowCoefs.resize(rowsize[row]);
          std::set<double> scalars = {1.0};

          // lambda for reformulating row to only contain variables with lower
          // bounds of zero (if possible)
          auto complementOrShift = [&](HighsInt direction, HighsCDouble& rhs,
                                       double& minAbsCoef, double& maxAbsCoef,
                                       double& dynamism) {
            minAbsCoef = kHighsInf;
            maxAbsCoef = 0.0;
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              // get column index and (absolute) coefficient
              HighsInt col = rowIndex[i];
              double val = direction * rowCoefs[i];
              double absval = std::abs(val);
              // compute minimum and maximum absolute coefficients along the way
              minAbsCoef = std::min(minAbsCoef, absval);
              maxAbsCoef = std::max(maxAbsCoef, absval);
              if (val < 0.0 && model->col_upper_[col] != kHighsInf) {
                // complement
                rhs -= val * static_cast<HighsCDouble>(model->col_upper_[col]);
              } else if (val > 0.0 && model->col_lower_[col] != -kHighsInf) {
                // shift
                rhs -= val * static_cast<HighsCDouble>(model->col_lower_[col]);
              } else {
                // unbounded variable; cannot shift or complement!
                return false;
              }
            }
            dynamism = maxAbsCoef / minAbsCoef;
            return true;
          };

          // undo shifting and complementation
          auto undoComplementOrShift = [&](HighsInt direction,
                                           HighsCDouble& roundedRhs) {
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              HighsInt col = rowIndex[i];
              double val = direction * rowCoefs[i];
              if (val < 0.0 && model->col_upper_[col] != kHighsInf) {
                // uncomplement
                roundedRowCoefs[i] = -roundedRowCoefs[i];
                roundedRhs += roundedRowCoefs[i] *
                              static_cast<HighsCDouble>(model->col_upper_[col]);
              } else if (val > 0.0 && model->col_lower_[col] != -kHighsInf) {
                // unshift
                roundedRhs += roundedRowCoefs[i] *
                              static_cast<HighsCDouble>(model->col_lower_[col]);
              }
              // flip coefficient sign for <= inequality
              roundedRowCoefs[i] *= direction;
            }
            // flip rhs sign for <= inequality
            roundedRhs *= direction;
          };

          // round row using given scalar
          auto roundRow = [&](double s, const HighsCDouble& rhs,
                              HighsCDouble& roundedRhs) {
            bool accept = false;
            // round rhs (using feasibility tolerance)
            HighsCDouble scalar = static_cast<HighsCDouble>(s);
            roundedRhs = ceil(rhs * scalar - primal_feastol);
            if (roundedRhs <= primal_feastol) return false;
            HighsCDouble rhsRatio = rhs / roundedRhs;

            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              // coefficient sign has not been flipped for complemented
              // variables; take absolute value of coefficient.
              double absCoef = std::abs(rowCoefs[i]);
              // round coefficient
              roundedRowCoefs[i] =
                  static_cast<double>(ceil(absCoef * scalar - kHighsTiny));
              // compare "normalised" coefficients, i.e. coefficients divided by
              // corresponding rhs.
              double threshold =
                  static_cast<double>(roundedRowCoefs[i] * rhsRatio);
              // return if coefficient is weaker
              if (absCoef < threshold - options->small_matrix_value)
                return false;
              // accept rounding if at least one coefficient is improved
              accept =
                  accept || (absCoef > threshold + options->small_matrix_value);
            }
            return accept;
          };

          // set up scalars suggested by Achterberg et al.
          auto setScalars = [&](double minAbsCoef, double maxAbsCoef) {
            for (HighsInt t = 1; t <= 5; t++) {
              scalars.emplace(t / maxAbsCoef);
              scalars.emplace(t / minAbsCoef);
              scalars.emplace((2 * t - 1) / (2 * minAbsCoef));
            }
          };

          // try different scalars and return if an improving one was found
          auto rowCanBeTightened = [&](const HighsCDouble& rhs,
                                       HighsCDouble& roundedRhs) {
            for (double s : scalars) {
              if (roundRow(s, rhs, roundedRhs)) return true;
            }
            return false;
          };

          // replace the model row by the rounded one
          auto updateRow = [&](HighsInt row, HighsInt direction,
                               const HighsCDouble& roundedRhs) {
            if (direction < 0)
              model->row_upper_[row] = static_cast<double>(roundedRhs);
            else
              model->row_lower_[row] = static_cast<double>(roundedRhs);
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              double delta = static_cast<double>(
                  static_cast<HighsCDouble>(roundedRowCoefs[i]) - rowCoefs[i]);
              if (std::fabs(delta) > options->small_matrix_value)
                addToMatrix(row, rowIndex[i], delta);
            }
          };

          // convert to >= inequality
          // direction = -1: <= constraint, direction = 1: >= constraint
          HighsInt direction =
              model->row_upper_[row] != kHighsInf ? HighsInt{-1} : HighsInt{1};
          // get rhs
          HighsCDouble rhs =
              direction < 0 ? -model->row_upper_[row] : model->row_lower_[row];

          // initialise
          HighsCDouble roundedRhs = 0.0;
          double minAbsCoef = 0.0;
          double maxAbsCoef = 0.0;
          double dynamism = 0.0;

          // complement or shift variables to have lower bounds of zero
          if (complementOrShift(direction, rhs, minAbsCoef, maxAbsCoef,
                                dynamism)) {
            // identify scalars for row
            if (dynamism <= maxDynamism) setScalars(minAbsCoef, maxAbsCoef);
            // find a scalar that produces improved coefficients
            if (rowCanBeTightened(rhs, roundedRhs)) {
              // undo complementation and shifting
              undoComplementOrShift(direction, roundedRhs);
              // replace row by rounded one
              updateRow(row, direction, roundedRhs);
            }
          }
        }
      }

      // check for redundancy again
      HPRESOLVE_CHECKED_CALL(checkRowRedundant(row));
      if (rowDeleted[row]) return Result::kOk;

      auto strengthenCoefs = [&](HighsCDouble& rhs, HighsInt direction,
                                 HighsCDouble maxAbsCoefValue) {
        // iterate over non-zero positions instead of iterating over the
        // HighsMatrixSlice (provided by HPresolve::getStoredRow) because the
        // latter contains pointers to Acol and Avalue that may be invalidated
        // if these vectors are reallocated (see std::vector::push_back
        // performed in HPresolve::addToMatrix).
        for (HighsInt rowiter : rowpositions) {
          // max. absolute coefficient should not be negative
          assert(maxAbsCoefValue >= 0);

          // get column index and coefficient
          HighsInt col = Acol[rowiter];
          double val = direction * Avalue[rowiter];

          // get lower and upper bounds
          double col_lower = impliedRowBounds.getImplVarLower(row, col);
          double col_upper = impliedRowBounds.getImplVarUpper(row, col);

          // skip continuous variables
          if (model->integrality_[col] == HighsVarType::kContinuous) continue;

          if (val > maxAbsCoefValue + primal_feastol) {
            assert(col_upper != kHighsInf);
            // new matrix coefficient is direction * maxAbsCoefValue; subtract
            // existing matrix coefficient to get delta
            HighsCDouble delta = direction * (maxAbsCoefValue - val);
            addToMatrix(row, col, static_cast<double>(delta));
            rhs += delta * col_upper;
          } else if (val < -maxAbsCoefValue - primal_feastol) {
            assert(col_lower != -kHighsInf);
            // new matrix coefficient is (-direction) * maxAbsCoefValue;
            // subtract existing matrix coefficient to get delta
            HighsCDouble delta = -direction * (maxAbsCoefValue + val);
            addToMatrix(row, col, static_cast<double>(delta));
            rhs += delta * col_lower;
          }
        }
      };

      // Never strengthen coefficients of a complementarity row or an SD
      // complementarity row.  The tightened row is
      // valid for the MIP feasible SET but has a different slack function:
      // points that were strictly slack become tight, which corrupts the
      // row-pair semantics "row active <=> dual free" enforced by branching
      // and propagation.  Carrier rows additionally are free rows kept alive
      // on purpose, for which the implied-activity arithmetic below would
      // produce maxAbsCoefValue = -inf.
      if (!isComplRow(row)) {
        if (model->row_lower_[row] == -kHighsInf) {
          // <= constraint: try to strengthen coefficients
          double impliedRowUpper = impliedRowBounds.getSumUpper(row);
          if (impliedRowUpper != kHighsInf) {
            HighsCDouble rhs = model->row_upper_[row];
            strengthenCoefs(rhs, HighsInt{1},
                            static_cast<HighsCDouble>(impliedRowUpper) -
                                model->row_upper_[row]);
            model->row_upper_[row] = static_cast<double>(rhs);
          }
        }

        if (model->row_upper_[row] == kHighsInf) {
          // >= constraint: try to strengthen coefficients
          double impliedRowLower = impliedRowBounds.getSumLower(row);
          if (impliedRowLower != -kHighsInf) {
            HighsCDouble rhs = model->row_lower_[row];
            strengthenCoefs(rhs, HighsInt{-1},
                            model->row_lower_[row] -
                                static_cast<HighsCDouble>(impliedRowLower));
            model->row_lower_[row] = static_cast<double>(rhs);
          }
        }
      }
    }
  }  // if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {

  // printf("implied bounds without tightenings: [%g,%g]\n", baseiRLower,
  //        baseiRUpper);

  auto checkForcingRow = [&](HighsInt row, HighsInt direction, double rowSide,
                             double impliedRowBound,
                             const HighsCDouble& dynamism,
                             HighsPostsolveStack::RowType rowType) {
    // A complementarity row is branched on and must survive; never treat it as
    // a forcing row (which would fix its variables and remove it).
    if (isComplRow(row)) return Result::kOk;
    // 1. direction =  1 (>=): forcing row if upper bound on constraint activity
    //                         is equal to row's lower bound
    // 2. direction = -1 (<=): forcing row if lower bound on constraint activity
    //                         is equal to row's upper bound
    // scale tolerance using dynamism (ratio between absolute largest and
    // smallest coefficients)
    if (direction * rowSide == -kHighsInf ||
        direction * impliedRowBound == kHighsInf ||
        abs(static_cast<HighsCDouble>(rowSide) -
            static_cast<HighsCDouble>(impliedRowBound)) >
            std::max(static_cast<double>(primal_feastol / dynamism),
                     std::numeric_limits<double>::epsilon()))
      return Result::kOk;

    // get stored row
    auto rowVector = getStoredRow();

    HighsInt nfixings = 0;
    for (const HighsSliceNonzero& nonzero : rowVector) {
      if (direction * nonzero.value() > 0) {
        if (model->col_upper_[nonzero.index()] <= implColUpper[nonzero.index()])
          ++nfixings;
      } else {
        if (model->col_lower_[nonzero.index()] >= implColLower[nonzero.index()])
          ++nfixings;
      }
    }

    if (nfixings != rowsize[row]) return Result::kOk;

    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleForcingRow);
    postsolve_stack.forcingRow(row, rowVector, rowSide, rowType);
    // already mark the row as deleted, since otherwise it would be
    // registered as changed/singleton in the process of fixing and
    // removing the contained columns
    markRowDeleted(row);
    for (const HighsSliceNonzero& nonzero : rowVector) {
      if (direction * nonzero.value() > 0) {
        // the upper bound of the column is as tight as the implied upper
        // bound or comes from this row, which means it is not used in the
        // rows implied bounds. Therefore we can fix the variable at its
        // upper bound.
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, nonzero.index()));
      } else {
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, nonzero.index()));
      }
    }
    // now the row might be empty, but not necessarily because the implied
    // column bounds might be implied by other rows in which case we
    // cannot fix the column
    postsolve_stack.redundantRow(row);
    // Row removal accounted for above

    // if there are any new row singletons, also remove them immediately
    HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleForcingRow);
    return checkLimits(postsolve_stack);
  };

  if (analysis_.allow_rule_[kPresolveRuleForcingRow]) {
    // Allow rule to consider forcing rows

    // store row and compute dynamism
    storeRow(row);
    HighsCDouble dynamism = computeDynamism(getStoredRow());

    // >= inequality
    HPRESOLVE_CHECKED_CALL(
        checkForcingRow(row, HighsInt{1}, model->row_lower_[row],
                        impliedRowBounds.getSumUpperOrig(row), dynamism,
                        HighsPostsolveStack::RowType::kGeq));
    if (rowDeleted[row]) return Result::kOk;

    // <= inequality
    HPRESOLVE_CHECKED_CALL(
        checkForcingRow(row, HighsInt{-1}, model->row_upper_[row],
                        impliedRowBounds.getSumLowerOrig(row), dynamism,
                        HighsPostsolveStack::RowType::kLeq));
    if (rowDeleted[row]) return Result::kOk;
  }

  // update implied bounds of all columns in given row
  HPRESOLVE_CHECKED_CALL(updateColImpliedBounds(row));

  // extract variable bound constraints
  extractVarBounds(row);

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::emptyCol(HighsPostsolveStack& postsolve_stack,
                                      HighsInt col) {
  // Normally always-on, but can be switched off via presolve_rule_off +
  // presolve_rule_off_allow_all: fixing a free empty column to a bound is an
  // OBJECTIVE-dependent choice (it fires even at zero cost), so it is unsound
  // for a reduced model re-solved with a changing objective.
  if (!analysis_.allow_rule_[kPresolveRuleEmptyCol]) return Result::kOk;
  // A complementarity member is never "empty" in the LP sense: its pair
  // (s * lambda = 0) is a constraint the LP does not see.  Fixing it by cost
  // sign alone is unsound (neos-3627168-kasai_0_100: a follower column with
  // both bound pairs live and the optimum at its upper bound was emptied by a
  // free-column substitution and pinned at its LOWER bound by cost sign,
  // forcing its upper-bound multiplier to 0 and the model to "Presolve:
  // Infeasible").  The sound version: collect the column's still-ACTIVE pair
  // targets -- a dual member must sit at 0, a primal member at the pair's
  // reference bound, and a pair whose dual partner is already pinned at 0
  // imposes nothing.  With exactly one target v that is also cost-optimal for
  // the empty column (cost 0, or the cost points at v), fixing to v satisfies
  // every live pair regardless of the partners and loses nothing; with two
  // targets (both bound pairs of a primal member live) or a cost pulling away
  // from v, keep the column and let the tree resolve the pair.  No live
  // target -> ordinary emptyCol.
  if (isComplMember(col)) {
    const double lb = model->col_lower_[col], ub = model->col_upper_[col];
    const double cost = model->col_cost_[col];
    bool keep = false;
    double target = std::numeric_limits<double>::quiet_NaN();  // none yet
    auto addTarget = [&](double v) {
      if (std::isnan(target)) target = v;
      else if (std::fabs(target - v) > primal_feastol) keep = true;
    };
    for (const auto& pr : model->bilevel_.pairs) {
      if (pr.second == col) addTarget(0.0);
      if (pr.first == col) {
        // partner already pinned at 0 -> this pair imposes nothing on col
        if (pr.second >= 0 && pr.second < model->num_col_ &&
            !colDeleted[pr.second] &&
            model->col_upper_[pr.second] <= primal_feastol)
          continue;
        addTarget(pr.bound_val);
      }
    }
    for (const auto& pr : model->bilevel_.row_pairs)
      if (pr.second == col) addTarget(0.0);
    if (!std::isnan(target)) {
      if (keep) return Result::kOk;
      const bool at_lb = std::fabs(target - lb) <= primal_feastol;
      const bool at_ub = std::fabs(target - ub) <= primal_feastol;
      const bool cost_ok =
          std::fabs(cost) <= options->dual_feasibility_tolerance ||
          (cost > 0 && at_lb) || (cost < 0 && at_ub);
      if (!cost_ok || !(at_lb || at_ub)) return Result::kOk;
      if (at_lb)
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
      else
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
      return checkLimits(postsolve_stack);
    }
    // no live pair left: fall through to the ordinary rule
  }
  // Capacity guard (see capacityGuard()): an empty column that is not an
  // untransformed primal column is kept rather than fixed by its cost
  // (capacityGuardKeepsCol).
  if (capacityGuardKeepsCol(postsolve_stack, col)) return Result::kOk;
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleEmptyCol);
  if ((model->col_cost_[col] > 0 && model->col_lower_[col] == -kHighsInf) ||
      (model->col_cost_[col] < 0 && model->col_upper_[col] == kHighsInf)) {
    if (std::abs(model->col_cost_[col]) <= options->dual_feasibility_tolerance)
      model->col_cost_[col] = 0;
    else
      return Result::kDualInfeasible;
  }

  if (model->col_cost_[col] > 0) {
    HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
  } else if (model->col_cost_[col] < 0 ||
             std::abs(model->col_upper_[col]) <
                 std::abs(model->col_lower_[col])) {
    HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
  } else if (model->col_lower_[col] != -kHighsInf) {
    HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
  } else {
    fixColToZero(postsolve_stack, col);
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleEmptyCol);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::colPresolve(HighsPostsolveStack& postsolve_stack,
                                         HighsInt col) {
  assert(!colDeleted[col]);
  const bool logging_on = analysis_.logging_on_;

  // check bounds
  bool isFixed;
  HPRESOLVE_CHECKED_CALL(checkColBounds(col, &isFixed));
  if (isFixed) {
    // remove fixed column
    postsolve_stack.removedFixedCol(col, model->col_lower_[col],
                                    model->col_cost_[col],
                                    getColumnVector(col));
    removeFixedCol(col);
    return checkLimits(postsolve_stack);
  }

  switch (colsize[col]) {
    case 0:
      return emptyCol(postsolve_stack, col);
    case 1:
      return singletonCol(postsolve_stack, col);
    default:
      break;
  }

  // detect strong / weak domination
  HPRESOLVE_CHECKED_CALL(detectDominatedCol(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // column is not (weakly) dominated

  // integer columns cannot be used to tighten bounds on dual multipliers
  if (mipsolver != nullptr) {
    // lambda for changing implied row dual
    auto modifyImpliedRowDualBound = [&](HighsInt col, HighsInt row,
                                         HighsInt direction,
                                         bool isBoundImplied, HighsInt numInf) {
      if (isBoundImplied && row != -1 && numInf == 1 &&
          direction * model->col_cost_[col] >= 0 && !isRanged(row)) {
        HighsInt nzPos = findNonzero(row, col);

        if (model->integrality_[col] != HighsVarType::kInteger ||
            (rowsizeInteger[row] == rowsize[row] &&
             rowCoefficientsIntegral(row, 1.0 / Avalue[nzPos]))) {
          if (direction * Avalue[nzPos] > 0)
            changeImplRowDualLower(row, 0.0, col);
          else
            changeImplRowDualUpper(row, 0.0, col);
        }
      }
    };

    // if there is an infinite or redundant column lower bound, the reduced
    // cost of the column must not be positive (i.e. <= 0; the upper bound on
    // the reduced cost is zero).
    modifyImpliedRowDualBound(col, colLowerSource[col], HighsInt{1},
                              isLowerImpliedForDual(col),
                              impliedDualRowBounds.getNumInfSumUpperOrig(col));

    // if there is an infinite or redundant column upper bound, the reduced
    // cost of the column must not be negative (i.e. >= 0; the lower bound on
    // the reduced cost is zero).
    modifyImpliedRowDualBound(col, colUpperSource[col], HighsInt{-1},
                              isUpperImpliedForDual(col),
                              impliedDualRowBounds.getNumInfSumLowerOrig(col));

    // check if variable is implied integer
    HPRESOLVE_CHECKED_CALL(static_cast<Result>(convertImpliedInteger(col)));

    // shift integral variables to have a lower bound of zero
    if (model->integrality_[col] != HighsVarType::kContinuous &&
        model->col_lower_[col] != 0.0 &&
        (model->col_lower_[col] != -kHighsInf ||
         model->col_upper_[col] != kHighsInf) &&
        model->col_upper_[col] - model->col_lower_[col] > 0.5) {
      // substitute with the bound that is smaller in magnitude and only
      // substitute if bound is not large for an integer
      if (std::abs(model->col_upper_[col]) > std::abs(model->col_lower_[col])) {
        if (std::abs(model->col_lower_[col]) < 1000.5)
          HPRESOLVE_CHECKED_CALL(transformColumn(postsolve_stack, col, 1.0,
                                                 model->col_lower_[col]));
      } else {
        if (std::abs(model->col_upper_[col]) < 1000.5)
          HPRESOLVE_CHECKED_CALL(transformColumn(postsolve_stack, col, -1.0,
                                                 model->col_upper_[col]));
      }
    }
  }

  // dual fixing
  HPRESOLVE_CHECKED_CALL(dualFixing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // singleton column stuffing
  HPRESOLVE_CHECKED_CALL(singletonColStuffing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // update dual implied bounds of all rows in given column
  if (model->integrality_[col] != HighsVarType::kInteger)
    updateRowDualImpliedBounds(col);

  return Result::kOk;
}

HPresolve::Result HPresolve::detectDominatedCol(
    HighsPostsolveStack& postsolve_stack, HighsInt col,
    bool handleSingletonRows) {
  assert(!colDeleted[col]);

  // Honour presolve_rule_off for DominatedCol.  detectDominatedCol fixes
  // columns on objective/dual (domination) grounds, so a caller that needs an
  // objective-independent presolve -- e.g. one that re-solves the reduced model
  // with a changing objective -- must be able to disable it.  Unlike
  // dominatedColumns(), this entry point had no allow_rule_ guard, so the mask
  // never reached it.  (allow_rule_ defaults to true, so this is a no-op unless
  // DominatedCol is explicitly in presolve_rule_off.)
  if (!analysis_.allow_rule_[kPresolveRuleDominatedCol]) return Result::kOk;

  // Dual reduction (dominated / forcing column): unsound when complementarity
  // is enforced outside the LP relaxation. See hasComplementarity().  Also
  // off under the capacity guard (see capacityGuard()).
  if (dualReductionsBanned()) return Result::kOk;

  // get bounds on column dual
  double colDualUpper =
      -impliedDualRowBounds.getSumLower(col, -model->col_cost_[col]);
  double colDualLower =
      -impliedDualRowBounds.getSumUpper(col, -model->col_cost_[col]);

  // compute dynamism
  HighsCDouble dynamism = computeDynamism(getColumnVector(col));

  const bool logging_on = analysis_.logging_on_;

  auto dominatedCol = [&](HighsInt col, double dualBound, double bound,
                          HighsInt direction) {
    // column is (strongly) dominated if the bounds on the column dual satisfy:
    // 1. lower bound >  dual feasibility tolerance (direction =  1) or
    // 2. upper bound < -dual feasibility tolerance (direction = -1).
    if (direction * dualBound <= options->dual_feasibility_tolerance)
      return Result::kOk;
    // cannot fix to +-infinity -> infeasible
    if (direction * bound == -kHighsInf) return Result::kDualInfeasible;
    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleDominatedCol);
    // fix variable
    if (direction > 0)
      HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
    else
      HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDominatedCol);
    // handle row singletons (if requested)
    if (handleSingletonRows)
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    return checkLimits(postsolve_stack);
  };

  auto weaklyDominatedCol = [&](HighsInt col, double dualBound, double bound,
                                double otherBound, const HighsCDouble& dynamism,
                                HighsInt direction) {
    // column is weakly dominated if the bounds on the column dual satisfy:
    // 1. lower bound >= -dual feasibility tolerance (direction =  1) or
    // 2. upper bound <=  dual feasibility tolerance (direction = -1).
    if (direction * dualBound < -options->dual_feasibility_tolerance)
      return Result::kOk;
    if (direction * bound != -kHighsInf) {
      if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleDominatedCol);
      // fix variable
      if (direction > 0)
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
      else
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
      analysis_.logging_on_ = logging_on;
      if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDominatedCol);
      // handle row singletons (if requested)
      if (handleSingletonRows)
        HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
      return checkLimits(postsolve_stack);
    } else if (analysis_.allow_rule_[kPresolveRuleForcingCol]) {
      // check for forcing column (see Andersen and Andersen, Presolving in
      // linear programming. Math. Program. 71, 221-245, 1995).
      // the column's lower bound is infinite (direction = 1) or its upper
      // bound is infinite (direction = -1).
      // now get lower bound (direction = 1) or upper bound (direction = -1) on
      // column dual using the original bounds on the row duals.
      double boundOnColDual = direction > 0
                                  ? -impliedDualRowBounds.getSumUpperOrig(
                                        col, -model->col_cost_[col])
                                  : -impliedDualRowBounds.getSumLowerOrig(
                                        col, -model->col_cost_[col]);
      if (std::abs(boundOnColDual) <=
          std::max(static_cast<double>(options->dual_feasibility_tolerance /
                                       dynamism),
                   std::numeric_limits<double>::epsilon())) {
        // 1. column dual's upper bound is zero (since the column's lower bound
        // is infinite) and column dual's lower bound is zero as well
        // (direction = 1) or
        // 2. column dual's lower bound is zero (since the column's upper bound
        // is infinite) and column dual's upper bound is zero as well
        // (direction = -1).
        // thus, the column dual is zero, and we can remove the column
        // and all its rows
        if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleForcingCol);
        postsolve_stack.forcingColumn(
            col, getColumnVector(col), model->col_cost_[col], otherBound,
            direction < 0, model->integrality_[col] == HighsVarType::kInteger);
        markColDeleted(col);
        HighsInt coliter = colhead[col];
        while (coliter != -1) {
          HighsInt row = Arow[coliter];
          double rhs = direction * Avalue[coliter] > 0.0
                           ? model->row_upper_[row]
                           : model->row_lower_[row];
          coliter = Anext[coliter];

          postsolve_stack.forcingColumnRemovedRow(col, row, rhs,
                                                  getRowVector(row));
          removeRow(row);
        }
        analysis_.logging_on_ = logging_on;
        if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleForcingCol);
        return checkLimits(postsolve_stack);
      }
    }
    return Result::kOk;
  };

  // check for dominated column
  HPRESOLVE_CHECKED_CALL(
      dominatedCol(col, colDualLower, model->col_lower_[col], HighsInt{1}));
  if (colDeleted[col]) return Result::kOk;

  HPRESOLVE_CHECKED_CALL(
      dominatedCol(col, colDualUpper, model->col_upper_[col], HighsInt{-1}));
  if (colDeleted[col]) return Result::kOk;

  // check for weakly dominated column
  HPRESOLVE_CHECKED_CALL(
      weaklyDominatedCol(col, colDualLower, model->col_lower_[col],
                         model->col_upper_[col], dynamism, HighsInt{1}));
  if (colDeleted[col]) return Result::kOk;

  HPRESOLVE_CHECKED_CALL(
      weaklyDominatedCol(col, colDualUpper, model->col_upper_[col],
                         model->col_lower_[col], dynamism, HighsInt{-1}));
  return Result::kOk;
}

void HPresolve::computeLocks(
    HighsInt col, bool considerObjective,
    std::function<bool(HighsInt, bool, bool)> lockCallback) const {
  // if the callback returns true, we stop examining the locks
  if (considerObjective) {
    // consider objective function
    if (model->col_cost_[col] < 0) {
      // downlock
      if (lockCallback(-1, true, false)) return;
    } else if (model->col_cost_[col] > 0) {
      // uplock
      if (lockCallback(-1, false, true)) return;
    }
  }

  // check coefficients
  for (const auto& nz : getColumnVector(col)) {
    // implied lower bound -> downlock
    bool hasDownLock = yieldsImpliedLowerBound(nz.index(), nz.value());
    // implied upper bound -> uplock
    bool hasUpLock = yieldsImpliedUpperBound(nz.index(), nz.value());
    // callback
    if (hasDownLock || hasUpLock) {
      if (lockCallback(nz.index(), hasDownLock, hasUpLock)) break;
    }
  }
}

// The dualFixing exemption under complementarity (see there): a column that
// is no pair member and appears in no pair row.
bool HPresolve::complDualFixExempt(HighsInt col) const {
  if (!options->bilevel_presolve_compl_dual_fixing || isComplMember(col))
    return false;
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos])
    if (isComplRow(Arow[pos])) return false;
  return true;
}

HPresolve::Result HPresolve::dualFixing(HighsPostsolveStack& postsolve_stack,
                                        HighsInt col) {
  // fix variables or tighten bounds using dual arguments
  // see section 4.4 "Dual fixing, substitution and bound strengthening",
  // Achterberg et al., Presolve Reductions in Mixed Integer Programming,
  // INFORMS Journal on Computing 32(2):473-506.
  // Honour presolve_rule_off for DualFixing: it argues from the objective (dual
  // values), so an objective-independent presolve must be able to disable it.
  // (allow_rule_ defaults to true -> no-op unless explicitly masked.)
  if (!analysis_.allow_rule_[kPresolveRuleDualFixing]) return Result::kOk;
  assert(!colDeleted[col]);

  // Dual reduction: unsound when complementarity is enforced outside the LP
  // (see hasComplementarity()). Dual fixing/substitution/bound strengthening
  // argue from the (leader) objective and reduced costs, which do not govern
  // the bilevel optimum; this is the reduction SOS/complementarity locks
  // disable in CPLEX/SCIP.
  //
  // One exception (bilevel_presolve_compl_dual_fixing, default on): the plain lock-based
  // fixing below is sound for a column that is no pair member and sits in no
  // pair row.  Moving such a column in its lock-free direction keeps every
  // row satisfied (that is what "no lock" means), changes no pair member and
  // no pair row's residual, so every complementarity condition still holds,
  // and the objective does not get worse -- an optimal solution survives.
  // For the bilevel KKT model this covers the leader columns that are
  // decoupled from the follower, which the upper-level presolve used to fix
  // in the front end.  Substitution, the single-equation extension and bound
  // strengthening stay banned under complementarity.
  //
  // The capacity guard (see capacityGuard()) keeps the same lock-based
  // fixing for untransformed primal columns only (capacityGuardKeepsCol):
  // fixing such a column is a restriction on that primal column, whatever
  // presolve has substituted in terms of it, and keeps an optimal point
  // (docs/sd_capacity_bound.md, class (P)).
  bool lockFixOnly = false;
  if (dualReductionsBanned()) {
    if (capacityGuardKeepsCol(postsolve_stack, col)) return Result::kOk;
    if (!complDualFixExempt(col)) return Result::kOk;
    lockFixOnly = true;
  }

  // return if variable is already fixed
  if (model->col_lower_[col] == model->col_upper_[col]) return Result::kOk;

  // struct for single equation handling
  struct equationNonZero {
    HighsInt col;
    double val;
    HighsInt mark;
  };

  // lambda for variable substitution
  auto substituteCol = [&](HighsInt col, HighsInt row, HighsInt direction,
                           double colBound, double otherColBound) {
    // check lhs and rhs for finiteness
    bool lhsFinite = model->row_lower_[row] != -kHighsInf;
    bool rhsFinite = model->row_upper_[row] != kHighsInf;

    // use storeRow and getStoredRow since getRowVector's rowroot[row] would be
    // overwritten by subsequent findNonZero calls, which would produce
    // undefined behavior
    storeRow(row);
    for (const auto& rowNz : getStoredRow()) {
      // skip column index that was passed to this lambda
      if (rowNz.index() == col) continue;

      // only consider non-fixed binary variables
      if (model->integrality_[rowNz.index()] != HighsVarType::kInteger ||
          model->col_lower_[rowNz.index()] != 0.0 ||
          model->col_upper_[rowNz.index()] != 1.0)
        continue;

      // skip binary variable if setting it to its lower bound does not make the
      // row redundant
      if ((rhsFinite && impliedRowBounds.getResidualSumUpperOrig(
                            row, rowNz.index(), rowNz.value()) >
                            model->row_upper_[row] + primal_feastol) ||
          (lhsFinite && impliedRowBounds.getResidualSumLowerOrig(
                            row, rowNz.index(), rowNz.value()) <
                            model->row_lower_[row] - primal_feastol))
        continue;

      // now compute the implied lower bound (direction = 1) or implied upper
      // bound (direction = -1) provided that the binary variable is set to its
      // upper bound.
      double bestBound =
          direction > 0
              ? computeImpliedLowerBound(col, rowNz.index(),
                                         model->col_upper_[rowNz.index()])
              : -computeImpliedUpperBound(col, rowNz.index(),
                                          model->col_upper_[rowNz.index()]);

      // check if lower / upper bound is implied
      if (bestBound >= direction * colBound - primal_feastol) {
        // substitute variable
        double offset = otherColBound;
        double scale = colBound - otherColBound;
        postsolve_stack.doubletonEquation(
            -1, col, rowNz.index(), 1.0, -scale, offset, model->col_lower_[col],
            model->col_upper_[col], 0.0, false, false,
            HighsPostsolveStack::RowType::kEq, HighsEmptySlice());
        markColDeleted(col);
        substitute(col, rowNz.index(), offset, scale);
        HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
        break;
      }
    }
    return Result::kOk;
  };

  // lambda that checks column for single equation handling
  auto checkColumn = [&](HighsInt col, HighsInt colDirection, HighsInt row) {
    if (colDirection * model->col_cost_[col] < 0) return false;
    for (const auto& colNz : getColumnVector(col)) {
      // skip equation we are inspecting; coefficient is positive (see sign
      // adjustment performed by caller)
      if (colNz.index() == row) continue;
      // skip redundant rows
      if (isRedundant(colNz.index())) continue;
      // another ranged row blocks variable in both directions -> cannot be a
      // candidate for fixing
      if (isRanged(colNz.index())) return false;
      // compute row direction
      HighsInt rowDirection =
          model->row_lower_[colNz.index()] == -kHighsInf &&
                  model->row_upper_[colNz.index()] != kHighsInf
              ? 1
              : -1;
      // coefficient must have the correct sign
      if (colDirection * rowDirection * colNz.value() < 0) return false;
    }
    return true;
  };

  // lambda that computes activities for single equation handling
  auto computeActivity = [&](HighsInt col, double val, HighsCDouble& activity,
                             bool& activityFinite, HighsInt direction) {
    // direction =  1 -> update upper bound on activity (supremum)
    // direction = -1 -> update lower bound on activity (infimum)
    double bound =
        direction * val > 0 ? model->col_upper_[col] : model->col_lower_[col];
    activityFinite = activityFinite && std::abs(bound) != kHighsInf;
    if (activityFinite) activity += static_cast<HighsCDouble>(val) * bound;
  };

  // lambda for fixing variables
  auto fixCols = [&](const std::vector<equationNonZero>& equationRowVector,
                     HighsInt direction) {
    for (const auto& rowNz : equationRowVector) {
      if (direction * rowNz.mark >= 0) continue;
      if (direction * rowNz.val > 0)
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, rowNz.col));
      else
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, rowNz.col));
    }
    return Result::kOk;
  };

  // lambda for handling single equations
  auto handleSingleEquation = [&](HighsInt row) {
    assert(isEquation(row));
    std::vector<equationNonZero> equationRowVector;
    equationRowVector.reserve(rowsize[row]);
    HighsInt numSPlus = 0;
    HighsInt numSMinus = 0;
    for (const auto& rowNz : getRowVector(row)) {
      // flip column direction if coefficient is negative
      // (equivalent to negating the column's coefficients)
      HighsInt colDirection = std::copysign(HighsInt{1}, rowNz.value());
      HighsInt mark = 0;
      if (checkColumn(rowNz.index(), colDirection, row)) {
        // store in S_+
        numSPlus++;
        mark = 1;
      } else if (checkColumn(rowNz.index(), -colDirection, row)) {
        // store in S_-
        numSMinus++;
        mark = -1;
      }
      // store non-zero
      equationRowVector.emplace_back(
          equationNonZero{rowNz.index(), rowNz.value(), mark});
    }
    // return if both sets are empty
    if (numSPlus == 0 && numSMinus == 0) return Result::kOk;
    // compute activities
    HighsCDouble activityTPlus = 0.0;
    HighsCDouble activityTMinus = 0.0;
    HighsCDouble activitySCPlus = 0.0;
    HighsCDouble activitySCMinus = 0.0;
    bool activityTPlusFinite = true;
    bool activityTMinusFinite = true;
    bool activitySCPlusFinite = true;
    bool activitySCMinusFinite = true;
    for (const auto& rowNz : equationRowVector) {
      if (rowNz.mark <= 0 ||
          model->integrality_[rowNz.col] != HighsVarType::kContinuous)
        // T_+
        computeActivity(rowNz.col, rowNz.val, activityTPlus,
                        activityTPlusFinite, HighsInt{1});
      else
        // S^C_+
        computeActivity(rowNz.col, rowNz.val, activitySCPlus,
                        activitySCPlusFinite, HighsInt{-1});
      if (rowNz.mark >= 0 ||
          model->integrality_[rowNz.col] != HighsVarType::kContinuous)
        // T_-
        computeActivity(rowNz.col, rowNz.val, activityTMinus,
                        activityTMinusFinite, HighsInt{-1});
      else
        // S^C_-
        computeActivity(rowNz.col, rowNz.val, activitySCMinus,
                        activitySCMinusFinite, HighsInt{1});
      // break if activities are not finite
      if ((numSMinus == 0 || !activityTPlusFinite || !activitySCPlusFinite) &&
          (numSPlus == 0 || !activityTMinusFinite || !activitySCMinusFinite))
        break;
    }
    // fix variables
    if (numSMinus > 0 && activityTPlusFinite && activitySCPlusFinite &&
        activityTPlus + activitySCPlus <=
            model->row_lower_[row] + primal_feastol)
      // fix all variables in S_-
      HPRESOLVE_CHECKED_CALL(fixCols(equationRowVector, HighsInt{1}));
    else if (numSPlus > 0 && activityTMinusFinite && activitySCMinusFinite &&
             activityTMinus + activitySCMinus >=
                 model->row_lower_[row] - primal_feastol)
      // fix all variables in S_+
      HPRESOLVE_CHECKED_CALL(fixCols(equationRowVector, HighsInt{-1}));
    return Result::kOk;
  };

  // lambda for computing tighter bounds
  auto hasTighterBound = [&](HighsInt col, HighsInt direction,
                             double currentBound, double& newBound) {
    // return if objective coefficient has wrong sign
    if (direction * model->col_cost_[col] < 0) return false;

    // do not accept huge bounds
    double hugeBound = primal_feastol / kHighsTiny;

    // compute worst-case bounds (direction = 1: lower bound,
    // direction = -1: upper bound)
    newBound = direction > 0 ? computeWorstCaseLowerBound(col)
                             : -computeWorstCaseUpperBound(col);

    // return if bound is too large
    if (newBound != -kHighsInf &&
        (newBound >= direction * currentBound - primal_feastol ||
         std::abs(newBound) > hugeBound))
      return false;

    // flip sign
    newBound *= direction;
    return true;
  };

  // lambda callback for lock computation
  HighsInt numDownLocks = 0;
  HighsInt numUpLocks = 0;
  HighsInt downLockRow = -1;
  HighsInt upLockRow = -1;
  auto lockCallback = [&](HighsInt row, bool hasDownLock, bool hasUpLock) {
    // count locks and remember row index
    if (hasUpLock) {
      numUpLocks++;
      upLockRow = row;
    }
    if (hasDownLock) {
      numDownLocks++;
      downLockRow = row;
    }
    // stop early if there are locks in both directions, since the variable
    // cannot be fixed in this case.
    return numDownLocks > 1 && numUpLocks > 1;
  };
  // compute locks
  computeLocks(col, true, lockCallback);

  // check if variable can be fixed
  if (numDownLocks == 0 || numUpLocks == 0) {
    // fix variable
    if (lockFixOnly) {
      // Under complementarity only a fix at a FINITE bound is exempt.  A
      // lock-free direction with an infinite bound is the case the
      // single-level rules settle first (zero cost: column and rows are
      // redundant; nonzero cost: unbounded), and those stay banned -- fixing
      // at +-inf here reported neos-2746589-doon_0_100 (optimum 1985.75)
      // "Primal infeasible or unbounded".
      const double target = numDownLocks == 0 ? model->col_lower_[col]
                                              : model->col_upper_[col];
      if (std::abs(target) == kHighsInf) return Result::kOk;
      ++complTiming.dualFixExemptFixes;
    }
    if (numDownLocks == 0)
      HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
    else
      HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
  } else if (!lockFixOnly) {
    bool hasSingleDownLock = numDownLocks == 1 && downLockRow != -1;
    bool hasSingleUpLock = numUpLocks == 1 && upLockRow != -1;
    if (hasSingleDownLock || hasSingleUpLock) {
      HighsInt equationRow =
          hasSingleDownLock && isEquation(downLockRow)
              ? downLockRow
              : (hasSingleUpLock && isEquation(upLockRow) ? upLockRow : -1);
      if (equationRow != -1 && !singleEquationChecked[equationRow]) {
        // see section 6.1 "Extension of dual fixing for single equations",
        // Achterberg et al., Presolve Reductions in Mixed Integer
        // Programming, INFORMS Journal on Computing 32(2):473-506.
        HPRESOLVE_CHECKED_CALL(handleSingleEquation(equationRow));
        singleEquationChecked[equationRow] = true;
        if (colDeleted[col]) return Result::kOk;
      } else if (mipsolver != nullptr && model->col_lower_[col] != -kHighsInf &&
                 model->col_upper_[col] != kHighsInf) {
        // try substitution
        if (hasSingleDownLock) {
          HPRESOLVE_CHECKED_CALL(substituteCol(col, downLockRow, HighsInt{1},
                                               model->col_upper_[col],
                                               model->col_lower_[col]));
          if (colDeleted[col]) return Result::kOk;
        }
        if (hasSingleUpLock) {
          HPRESOLVE_CHECKED_CALL(substituteCol(col, upLockRow, HighsInt{-1},
                                               model->col_lower_[col],
                                               model->col_upper_[col]));
          if (colDeleted[col]) return Result::kOk;
        }
      }
    }
    // try to strengthen bounds
    double newBound = 0.0;
    if (hasTighterBound(col, HighsInt{1}, model->col_upper_[col], newBound)) {
      // do not make bounds inconsistent
      newBound = std::max(newBound, model->col_lower_[col]);
      // update upper bound
      if (newBound < model->col_upper_[col] - primal_feastol) {
        if (newBound == model->col_lower_[col])
          HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
        else if (model->integrality_[col] != HighsVarType::kContinuous)
          HPRESOLVE_CHECKED_CALL(changeColUpper(col, newBound));
      }
    } else if (hasTighterBound(col, HighsInt{-1}, model->col_lower_[col],
                               newBound)) {
      // do not make bounds inconsistent
      newBound = std::min(newBound, model->col_upper_[col]);
      if (newBound > model->col_lower_[col] + primal_feastol) {
        // update lower bound
        if (newBound == model->col_upper_[col])
          HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
        else if (model->integrality_[col] != HighsVarType::kContinuous)
          HPRESOLVE_CHECKED_CALL(changeColLower(col, newBound));
      }
    }
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::singletonColStuffing(
    HighsPostsolveStack& postsolve_stack, HighsInt col) {
  // singleton column stuffing
  // see Gamrath, G., Koch, T., Martin, A. et al., Progress in presolving
  // for mixed integer programming, Math. Prog. Comp. 7, 367–398 (2015).

  // Honour presolve_rule_off for ColStuffing: stuffing argues from the
  // objective, so an objective-independent presolve must be able to disable it.
  // (allow_rule_ defaults to true -> no-op unless explicitly masked.)
  if (!analysis_.allow_rule_[kPresolveRuleColStuffing]) return Result::kOk;

  // Dual reduction (stuffing argues from the objective): unsound when
  // complementarity is enforced outside the LP. See hasComplementarity().
  // Also off under the capacity guard (see capacityGuard()).
  if (dualReductionsBanned()) return Result::kOk;

  // count number of fixed columns
  HighsInt numFixedCols = 0;

  struct candidate {
    HighsInt col;
    double val;
    HighsInt multiplier;
  };

  auto isSingleton = [&](HighsInt col) {
    return (!colDeleted[col] && colsize[col] == 1 &&
            model->col_lower_[col] != model->col_upper_[col]);
  };

  auto sortCols = [&](std::vector<candidate>& vec) {
    pdqsort(vec.begin(), vec.end(),
            [&](const candidate& c1, const candidate& c2) {
              return model->col_cost_[c1.col] / c1.val <
                     model->col_cost_[c2.col] / c2.val;
            });
  };

  // lambda for updating row activity bounds
  auto updateActivityBounds = [&](HighsCDouble& sumLower,
                                  HighsCDouble& sumUpper, bool& sumLowerFinite,
                                  bool& sumUpperFinite, double aj,
                                  double lowerSumBound, double upperSumBound) {
    sumLowerFinite = sumLowerFinite && std::abs(lowerSumBound) != kHighsInf;
    sumUpperFinite = sumUpperFinite && std::abs(upperSumBound) != kHighsInf;
    if (sumLowerFinite)
      sumLower += aj * static_cast<HighsCDouble>(lowerSumBound);
    if (sumUpperFinite)
      sumUpper += aj * static_cast<HighsCDouble>(upperSumBound);
  };

  // lambda for storing a candidate
  auto addCandidate = [&](std::vector<candidate>& candidates, HighsInt col,
                          double val, HighsInt direction, double& minWeight,
                          double& maxWeight, size_t& numIntegerCandidates) {
    if (model->integrality_[col] == HighsVarType::kInteger)
      numIntegerCandidates++;

    minWeight = std::min(minWeight, direction * val);
    maxWeight = std::max(maxWeight, direction * val);
    candidates.push_back(candidate{col, val, direction});
  };

  // lambda for fixing a variable
  auto fixCol = [&](HighsInt col, HighsInt direction) {
    if (direction < 0)
      HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
    else
      HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
    return Result::kOk;
  };

  // lambda for computing candidates for stuffing
  auto computeCandidates = [&](HighsInt row, HighsInt direction,
                               std::vector<candidate>& candidates,
                               HighsCDouble& sumLower, HighsCDouble& sumUpper,
                               bool& sumLowerFinite, bool& sumUpperFinite,
                               size_t& numIntegerCandidates, double& minWeight,
                               double& maxWeight, bool allowIntegerCandidates) {
    // vectors for candidates and activity bounds
    candidates.clear();
    candidates.reserve(rowsize[row]);
    sumLower = 0.0;
    sumUpper = 0.0;
    sumLowerFinite = true;
    sumUpperFinite = true;
    numIntegerCandidates = 0;
    minWeight = kHighsInf;
    maxWeight = -kHighsInf;

    for (auto& nz : getRowVector(row)) {
      // get column index, coefficient, cost and bounds
      HighsInt j = nz.index();
      double aj = direction * nz.value();
      double cj = model->col_cost_[j];
      double sumLowerBound = model->col_lower_[j];
      double sumUpperBound = model->col_upper_[j];
      bool isCandidate = allowIntegerCandidates ||
                         model->integrality_[j] != HighsVarType::kInteger;
      if (isSingleton(j)) {
        // check singleton
        if (aj > 0) {
          if (cj >= 0)
            // dual fixing: fix to lower bound
            sumUpperBound = sumLowerBound;
          else if (isCandidate) {
            // candidate for stuffing
            sumUpperBound = sumLowerBound;
            addCandidate(candidates, j, aj, HighsInt{1}, minWeight, maxWeight,
                         numIntegerCandidates);
          }
        } else {
          // aj < 0
          assert(aj < 0);
          if (cj <= 0)
            // dual fixing: fix to upper bound
            sumLowerBound = sumUpperBound;
          else if (isCandidate) {
            // candidate for stuffing; multiply column with -1
            sumLowerBound = sumUpperBound;
            addCandidate(candidates, j, aj, HighsInt{-1}, minWeight, maxWeight,
                         numIntegerCandidates);
          }
        }
      }
      // update activities
      if (aj < 0) std::swap(sumLowerBound, sumUpperBound);
      updateActivityBounds(sumLower, sumUpper, sumLowerFinite, sumUpperFinite,
                           aj, sumLowerBound, sumUpperBound);
      if (!sumLowerFinite && !sumUpperFinite) return false;
    }
    return true;
  };

  // lambda for computing and checking candidates for stuffing
  auto checkCandidates = [&](HighsInt row, HighsInt direction,
                             std::vector<candidate>& candidates,
                             HighsCDouble& sumLower, HighsCDouble& sumUpper,
                             bool& sumLowerFinite, bool& sumUpperFinite) {
    // number of integer candidates and weights
    size_t numIntegerCandidates;
    double minWeight;
    double maxWeight;

    // compute candidates
    if (computeCandidates(row, direction, candidates, sumLower, sumUpper,
                          sumLowerFinite, sumUpperFinite, numIntegerCandidates,
                          minWeight, maxWeight, true)) {
      // return if there are no integer columns
      if (numIntegerCandidates == 0) return true;
      // all columns need to have same weights if we only have integer
      // columns
      if (numIntegerCandidates == candidates.size()) {
        if (minWeight != maxWeight) return false;
        return true;
      }
    }

    // recompute candidates without integer columns
    if (numIntegerCandidates > 0 &&
        computeCandidates(row, direction, candidates, sumLower, sumUpper,
                          sumLowerFinite, sumUpperFinite, numIntegerCandidates,
                          minWeight, maxWeight, false))
      return true;

    return false;
  };

  // lambda for actual stuffing
  auto checkRow = [&](HighsInt row, double rhs, HighsInt direction) {
    // skip row if rhs is not finite
    if (direction * rhs == kHighsInf) return Result::kOk;

    // vectors for candidates and activity bounds
    std::vector<candidate> candidates;
    HighsCDouble sumLower;
    HighsCDouble sumUpper;
    bool sumLowerFinite;
    bool sumUpperFinite;

    // compute candidates
    if (!checkCandidates(row, direction, candidates, sumLower, sumUpper,
                         sumLowerFinite, sumUpperFinite))
      return Result::kOk;

    // sort candidates
    sortCols(candidates);

    // check candidates
    for (const auto& t : candidates) {
      // both bounds have to be finite
      if (model->col_lower_[t.col] == -kHighsInf ||
          model->col_upper_[t.col] == kHighsInf)
        break;
      // compute delta (bound difference)
      HighsCDouble delta =
          t.multiplier * t.val *
          (static_cast<HighsCDouble>(model->col_upper_[t.col]) -
           static_cast<HighsCDouble>(model->col_lower_[t.col]));
      // check if variable can be fixed
      if (sumUpperFinite &&
          delta - (direction * rhs - sumUpper) <= primal_feastol) {
        numFixedCols++;
        HPRESOLVE_CHECKED_CALL(fixCol(t.col, t.multiplier));
      } else if (sumLowerFinite &&
                 delta - (sumLower - direction * rhs) <= primal_feastol) {
        // Previously
        //
        // direction * rhs <= sumLower + primal_feastol
        //
        // But this led to fixing at -t.multiplier until row activity
        // was at its bound, which is primal optmal but degenerate,
        // and does not yield an optimal basis if column costs are
        // positive
        numFixedCols++;
        HPRESOLVE_CHECKED_CALL(fixCol(t.col, -t.multiplier));
      }
      // update row activities
      if (sumLowerFinite) sumLower += delta;
      if (sumUpperFinite) sumUpper += delta;
    }

    return Result::kOk;
  };

  // consider only non-fixed singleton columns
  if (!isSingleton(col)) return Result::kOk;

  // get row index
  HighsInt row = Arow[colhead[col]];

  // return if we have an empty or singleton row or row is ranged
  if (rowsize[row] <= 1 || isRanged(row)) return Result::kOk;

  // check row
  HPRESOLVE_CHECKED_CALL(checkRow(row, model->row_upper_[row], HighsInt{1}));
  HPRESOLVE_CHECKED_CALL(checkRow(row, model->row_lower_[row], HighsInt{-1}));

  if (numFixedCols > 0)
    highsLogDev(options->log_options, HighsLogType::kDetailed,
                "Singleton column stuffing fixed %d columns\n",
                static_cast<int>(numFixedCols));

  return Result::kOk;
}

HPresolve::Result HPresolve::enumerateSolutions(
    HighsPostsolveStack& postsolve_stack) {
  // enumerate all solutions for pure binary constraints with a small number of
  // variables
  mipsolver->profiling_->start(kMipClockEnumerationPresolve);

  // prepare probing
  bool firstCall = false;
  Result prepareResult = prepareProbing(postsolve_stack, firstCall);
  if (prepareResult != Result::kOk) {
    mipsolver->profiling_->stop(kMipClockEnumerationPresolve);
    return prepareResult;
  }

  HighsDomain& domain = mipsolver->mipdata_->getDomain();
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  typedef std::tuple<double, double, HighsInt, HighsInt, uint32_t> candidateRow;

  // maximum size of a row and maximum number of rows that will be checked
  const size_t maxRowSize = 8;
  const HighsInt maxNumRowsChecked = 400;
  const size_t maxNumSolutions = 1 << maxRowSize;
  // maximum percentage of overlap
  const size_t maxPercentageRowOverlap = 50;
  // maximum number of consecutive fails
  const HighsInt maxNumFails = 6;

  // lambda for checking binary rows
  auto getBinaryRow = [&](HighsInt row, std::vector<HighsInt>& binvars,
                          size_t& numnzs) {
    numnzs = 0;
    for (HighsInt j = mipsolver->mipdata_->ARstart_[row];
         j < mipsolver->mipdata_->ARstart_[row + 1]; j++) {
      // get index
      HighsInt col = mipsolver->mipdata_->ARindex_[j];
      // skip fixed variables
      if (domain.isFixed(col)) continue;
      // skip row if there are non-binary variables or maximum number of
      // elements is reached
      if (!domain.isBinary(col) || numnzs >= maxRowSize) return false;
      // store binary variable
      binvars[numnzs++] = col;
    }
    if (numnzs == 0) return false;
    pdqsort(binvars.begin(), binvars.begin() + numnzs);
    return true;
  };

  // lambda for computing row score
  auto computeRowScore = [&](const std::vector<HighsInt>& binvars,
                             size_t numnzs) {
    int64_t score = 0;
    HighsInt score2 = 0;
    for (size_t i = 0; i < numnzs; i++) {
      auto probingScore = computeProbingScore(binvars[i]);
      score += probingScore.first;
      score2 += probingScore.second;
    }
    return std::make_pair<double, double>(score / static_cast<double>(numnzs),
                                          score2 / static_cast<double>(numnzs));
  };

  // lambda for computing row signature
  auto computeRowSignature = [&](const std::vector<HighsInt>& binvars,
                                 size_t numnzs) {
    uint32_t signature = 0;
    for (size_t i = 0; i < numnzs; i++) {
      HighsInt colHashedPos = (HighsHashHelpers::hash(binvars[i]) >> 59);
      assert(colHashedPos < 32);
      signature |= 1 << colHashedPos;
    }
    return signature;
  };

  // lambda for computing overlap of two binary rows
  auto computeRowOverlap = [&](const std::vector<HighsInt>& binvars,
                               const std::vector<HighsInt>& binvars2,
                               size_t numnzs, size_t numnzs2) {
    size_t overlap = 0;
    size_t ir = 0;
    size_t ir2 = 0;
    while (ir < numnzs && ir2 < numnzs2) {
      if (binvars[ir] < binvars2[ir2])
        ir++;
      else if (binvars[ir] > binvars2[ir2])
        ir2++;
      else {
        ir++;
        ir2++;
        overlap++;
      }
    }
    return overlap;
  };

  // lambda for compiling candidate rows
  auto compileRows = [&](std::vector<candidateRow>& rows) {
    std::vector<HighsInt> binvars(maxRowSize);
    size_t numnzs = 0;
    HighsRandom random(options->random_seed);
    for (HighsInt i = 0; i < mipsolver->numRow(); i++) {
      // skip redundant rows
      if (domain.isRedundantRow(i)) continue;
      // skip non-binary rows
      if (!getBinaryRow(i, binvars, numnzs)) continue;
      // compute row score
      auto score = computeRowScore(binvars, numnzs);
      // add row to vector
      rows.emplace_back(-score.first, -score.second, random.integer(), i,
                        computeRowSignature(binvars, numnzs));
    }
  };

  // lambda for removing similar rows
  auto removeSimilarRows = [&](std::vector<candidateRow>& rows) {
    if (rows.size() <= 1) return;
    std::vector<HighsInt> binvars(maxRowSize);
    std::vector<HighsInt> binvars2(maxRowSize);
    size_t numnzs;
    size_t numnzs2;
    HighsInt numRowsAccepted = 0;
    HighsInt numRowsRemoved = 0;
    size_t numComparisons = 0;
    for (size_t i = 0; i < rows.size() - 1; i++) {
      // get row index and skip removed rows
      HighsInt r = std::get<3>(rows[i]);
      if (r == -1) continue;
      // check if maximum number of rows is reached
      if ((++numRowsAccepted) >= maxNumRowsChecked) break;
      // get indices of binary variables in the row
      getBinaryRow(r, binvars, numnzs);
      // initialise counters
      HighsInt numRowsActive = 0;
      HighsInt oldNumRowsRemoved = numRowsRemoved;
      for (size_t ii = i + 1; ii < rows.size(); ii++) {
        // get row index and skip removed rows
        HighsInt& r2 = std::get<3>(rows[ii]);
        if (r2 == -1) continue;
        // compare signatures to see if there may be overlap
        numRowsActive++;
        if ((std::get<4>(rows[i]) & std::get<4>(rows[ii])) == 0) continue;
        // get indices of binary variables in the row
        getBinaryRow(r2, binvars2, numnzs2);
        // check if there is too much overlap (compute overlap coefficient)
        numComparisons++;
        size_t overlap = computeRowOverlap(binvars, binvars2, numnzs, numnzs2);
        if ((100 * overlap) / std::min(numnzs, numnzs2) >
            maxPercentageRowOverlap) {
          // mark row for removal
          numRowsRemoved++;
          r2 = -1;
        }
      }
      // stop iterating if at most one of the remaining rows is active (not
      // deleted)
      if (numRowsActive - numRowsRemoved + oldNumRowsRemoved <= 1) break;
    }
    if (numRowsRemoved > 0)
      rows.erase(std::remove_if(rows.begin(), rows.end(),
                                [](const candidateRow& p) {
                                  return std::get<3>(p) == -1;
                                }),
                 rows.end());
    if (rows.size() > static_cast<size_t>(maxNumRowsChecked))
      rows.resize(maxNumRowsChecked);
  };

  // vector of rows
  std::vector<candidateRow> rows;
  rows.reserve(model->num_row_);

  // compile rows and sort them
  compileRows(rows);
  pdqsort(rows.begin(), rows.end());

  // remove similar rows
  removeSimilarRows(rows);

  // vectors for storing branching decisions and solutions
  struct branch {
    size_t numDomainChanges;
    size_t numChangedCols;
  };
  std::vector<std::array<HighsInt, maxNumSolutions>> solutions(maxRowSize);
  std::vector<HighsInt> vars(maxRowSize);
  std::vector<branch> branches(maxRowSize);
  std::vector<HighsInt> worstCaseBounds(model->num_col_);
  std::vector<double> worstCaseLowerBound(model->num_col_, kHighsInf);
  std::vector<double> worstCaseUpperBound(model->num_col_, -kHighsInf);
  std::vector<double> col_lower(domain.col_lower_);
  std::vector<double> col_upper(domain.col_upper_);

  // lambda for finding a variable to branch on
  auto findBranchVar = [&](size_t numVars) {
    // find variable for branching
    for (size_t i = 0; i < numVars; i++)
      if (!domain.isFixed(vars[i])) return vars[i];
    return HighsInt{-1};
  };

  // lambda for branching (just performs initial lower branch)
  auto doBranch = [&](size_t numVars, HighsInt& numBranches) {
    // find variable for branching
    HighsInt branchvar = findBranchVar(numVars);
    assert(branchvar >= 0);

    // branch downwards
    branches[++numBranches] = {domain.getDomainChangeStack().size(),
                               domain.getChangedCols().size()};
    domain.changeBound(HighsBoundType::kUpper, branchvar, 0);
  };

  // lambda for backtracking
  auto doBacktrack = [&](HighsInt& numBranches) {
    while (numBranches >= 0) {
      // get column index
      const auto& domchg =
          domain.getDomainChangeStack()[branches[numBranches].numDomainChanges];
      HighsInt col = domchg.column;
      HighsBoundType bndtype = domchg.boundtype;
      // backtrack
      domain.backtrack();
      domain.clearChangedCols(
          static_cast<HighsInt>(branches[numBranches].numChangedCols));
      if (bndtype == HighsBoundType::kUpper) {
        // branch upwards
        domain.changeBound(HighsBoundType::kLower, col, 1);
        break;
      } else {
        // remove branch
        branches[numBranches--] = {0, 0};
      }
    }
    // check if enumeration is complete
    return (numBranches >= 0);
  };

  // lambda for checking whether the values of two binary variables are
  // identical in all feasible solutions
  auto identicalVars = [&](size_t numSolutions, size_t index1, size_t index2) {
    for (size_t sol = 0; sol < numSolutions; sol++) {
      if (solutions[index1][sol] != solutions[index2][sol]) return false;
    }
    return true;
  };

  // lambda for checking whether the values of two binary variables are
  // complementary in all feasible solutions
  auto complementaryVars = [&](size_t numSolutions, size_t index1,
                               size_t index2) {
    for (size_t sol = 0; sol < numSolutions; sol++) {
      if (solutions[index1][sol] != 1 - solutions[index2][sol]) return false;
    }
    return true;
  };

  auto handleInfeasibility = [&](bool infeasible) {
    if (infeasible) {
      mipsolver->profiling_->stop(kMipClockEnumerationPresolve);
      return Result::kPrimalInfeasible;
    }
    return Result::kOk;
  };

  auto removeWorstCaseBounds = [&](size_t pos, size_t& numWorstCaseBounds) {
    worstCaseLowerBound[worstCaseBounds[pos]] = kHighsInf;
    worstCaseUpperBound[worstCaseBounds[pos]] = -kHighsInf;
    worstCaseBounds[pos] = worstCaseBounds[numWorstCaseBounds - 1];
    worstCaseBounds[numWorstCaseBounds - 1] = 0;
    numWorstCaseBounds--;
  };

  auto updateWorstCaseBounds = [&](HighsInt col) {
    // update worst-case bounds
    worstCaseLowerBound[col] =
        std::min(worstCaseLowerBound[col], domain.col_lower_[col]);
    worstCaseUpperBound[col] =
        std::max(worstCaseUpperBound[col], domain.col_upper_[col]);
    // check if worst-case bounds are not tighter than global bounds
    return (worstCaseLowerBound[col] <= col_lower[col] &&
            worstCaseUpperBound[col] >= col_upper[col]);
  };

  auto handleSolution =
      [&](size_t numVars, size_t& numSolutions, size_t& numWorstCaseBounds,
          size_t& minNumActiveCols, size_t& maxNumActiveCols) {
        // propagate
        domain.propagate();
        if (domain.infeasible()) return;
        // handling of worst-case bounds
        if (numSolutions == 0) {
          // initialize
          for (HighsInt col : domain.getChangedCols()) {
            worstCaseBounds[numWorstCaseBounds++] = col;
            updateWorstCaseBounds(col);
          }
        } else {
          size_t i = 0;
          while (i < numWorstCaseBounds) {
            HighsInt col = worstCaseBounds[i];
            if (!domain.isChangedCol(col)) {
              // no bound changes for this variable -> reset worst-case
              // bounds and remove variable
              removeWorstCaseBounds(i, numWorstCaseBounds);
            } else {
              // update worst-case bounds
              if (updateWorstCaseBounds(col))
                removeWorstCaseBounds(i, numWorstCaseBounds);
              else
                i++;
            }
          }
        }
        // store solution and compute minimum and maximum number of active
        // variables (i.e. those having solution value of 1)
        size_t numActiveCols = 0;
        for (size_t i = 0; i < numVars; i++) {
          HighsInt solValue = domain.col_lower_[vars[i]] == 0.0 ? 0 : 1;
          solutions[i][numSolutions] = solValue;
          if (solValue != 0) numActiveCols++;
        }
        minNumActiveCols = std::min(minNumActiveCols, numActiveCols);
        maxNumActiveCols = std::max(maxNumActiveCols, numActiveCols);
        numSolutions++;
      };

  // loop over candidate rows
  HighsInt numCliquesFound = 0;
  HighsInt numFails = 0;
  bool timeLimitReached = false;
  for (const auto& r : rows) {
    // get row index
    HighsInt row = std::get<3>(r);
    // skip redundant rows
    if (domain.isRedundantRow(row)) continue;
    // check row
    size_t numVars = 0;
    if (!getBinaryRow(row, vars, numVars)) continue;

    // main loop
    HighsInt numBranches = -1;
    size_t numWorstCaseBounds = 0;
    size_t numSolutions = 0;
    size_t minNumActiveCols = numVars;
    size_t maxNumActiveCols = 0;
    size_t numIterations = 0;
    while (true) {
      // One row's enumeration propagates the domain at up to 2^maxRowSize
      // leaves, and each propagation can walk a long row (issue #131).  At
      // the limit, undo every branch of this row and drop what it found so
      // far: the domain is then as before the row, and finaliseProbing below
      // applies only what the finished rows found
      if (checkLoopTimeLimit(numIterations++, kEnumerationTimeCheckInterval,
                             "the enumeration loop") == Result::kStopped) {
        while (numBranches >= 0) {
          domain.backtrack();
          domain.clearChangedCols(
              static_cast<HighsInt>(branches[numBranches].numChangedCols));
          branches[numBranches--] = {0, 0};
        }
        timeLimitReached = true;
        break;
      }
      bool backtrack = domain.infeasible();
      if (!backtrack) {
        backtrack = findBranchVar(numVars) < 0;
        if (backtrack)
          handleSolution(numVars, numSolutions, numWorstCaseBounds,
                         minNumActiveCols, maxNumActiveCols);
      }
      // branch or backtrack
      if (!backtrack)
        doBranch(numVars, numBranches);
      else if (!doBacktrack(numBranches))
        break;
    }

    if (timeLimitReached) break;

    // no solutions -> infeasible
    HPRESOLVE_CHECKED_CALL(handleInfeasibility(numSolutions == 0));

    // store current number of bound changes etc.
    size_t oldNumChangedCols = domain.getChangedCols().size();
    HighsInt oldNumCliques = cliquetable.numCliques();
    size_t oldNumSubstitutions = cliquetable.getSubstitutions().size();

    // check if all variables form a clique
    if (maxNumActiveCols == 1 || minNumActiveCols == numVars - 1) {
      numCliquesFound++;
      std::vector<HighsCliqueTable::CliqueVar> clique(numVars);
      for (size_t i = 0; i < numVars; i++)
        clique[i] =
            HighsCliqueTable::CliqueVar(vars[i], maxNumActiveCols == 1 ? 1 : 0);
      cliquetable.addClique(*mipsolver, clique.data(),
                            static_cast<HighsInt>(numVars),
                            minNumActiveCols == maxNumActiveCols);
      HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
    }

    // analyse worst-case bounds
    for (size_t i = 0; i < numWorstCaseBounds; i++) {
      HighsInt col = worstCaseBounds[i];
      if (worstCaseLowerBound[col] > domain.col_lower_[col]) {
        // tighten lower bound
        domain.changeBound(HighsBoundType::kLower, col,
                           worstCaseLowerBound[col],
                           HighsDomain::Reason::unspecified());
        HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
      }
      if (worstCaseUpperBound[col] < domain.col_upper_[col]) {
        // tighten upper bound
        domain.changeBound(HighsBoundType::kUpper, col,
                           worstCaseUpperBound[col],
                           HighsDomain::Reason::unspecified());
        HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
      }
      // clean up
      worstCaseLowerBound[col] = kHighsInf;
      worstCaseUpperBound[col] = -kHighsInf;
      worstCaseBounds[i] = 0;
    }

    for (size_t i = 0; i < numVars - 1; i++) {
      // get column index
      HighsInt col = vars[i];
      for (size_t ii = i + 1; ii < numVars; ii++) {
        // get column index
        HighsInt col2 = vars[ii];
        // check if two binary variables take identical or complementary
        // values in all feasible solutions
        if (identicalVars(numSolutions, i, ii)) {
          // add clique (1 - x_1) + x_2 = 1 to clique table
          numCliquesFound++;
          std::array<HighsCliqueTable::CliqueVar, 2> clique;
          clique[0] = HighsCliqueTable::CliqueVar(col, 0);
          clique[1] = HighsCliqueTable::CliqueVar(col2, 1);
          cliquetable.addClique(*mipsolver, clique.data(), 2, true);
          HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
        } else if (complementaryVars(numSolutions, i, ii)) {
          // add clique (1 - x_1) + (1 - x_2) = 1 to clique table
          numCliquesFound++;
          std::array<HighsCliqueTable::CliqueVar, 2> clique;
          clique[0] = HighsCliqueTable::CliqueVar(col, 0);
          clique[1] = HighsCliqueTable::CliqueVar(col2, 0);
          cliquetable.addClique(*mipsolver, clique.data(), 2, true);
          HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
        }
      }
    }

    // update bounds
    size_t numChangedCols = domain.getChangedCols().size();
    for (HighsInt col : domain.getChangedCols()) {
      col_lower[col] = domain.col_lower_[col];
      col_upper[col] = domain.col_upper_[col];
    }

    // clear changed cols
    domain.clearChangedCols();

    // check if solution enumeration failed
    if (numChangedCols != oldNumChangedCols ||
        cliquetable.numCliques() != oldNumCliques ||
        cliquetable.getSubstitutions().size() != oldNumSubstitutions)
      numFails = 0;
    else {
      numFails++;
      if (numFails > maxNumFails) break;
    }
  }

  // finalise probing.  After a time-limit stop the clock is past the limit,
  // so checkLimits would end finaliseProbing at its first clock read, which
  // comes at once when the reduction count is a multiple of 1024 (issue
  // #153).  finaliseProbing therefore runs without reading the clock and
  // applies all that the finished rows found; the stop is returned below
  HighsInt numVarsFixed = 0;
  HighsInt numBndsTightened = 0;
  HighsInt numVarsSubstituted = 0;
  HighsInt liftedNonzeros = 0;
  finishing_after_time_stop_ = timeLimitReached;
  const Result finalised =
      finaliseProbing(postsolve_stack, firstCall, numVarsFixed,
                      numBndsTightened, numVarsSubstituted, liftedNonzeros);
  finishing_after_time_stop_ = false;
  HPRESOLVE_CHECKED_CALL(finalised);

  if (numVarsFixed > 0 || numBndsTightened > 0 || numVarsSubstituted > 0)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Enumeration presolve fixed %d columns, tightened %d bounds "
                "and performed %d substitutions\n",
                static_cast<int>(numVarsFixed),
                static_cast<int>(numBndsTightened),
                static_cast<int>(numVarsSubstituted));

  mipsolver->profiling_->stop(kMipClockEnumerationPresolve);

  if (timeLimitReached) return Result::kStopped;
  return checkLimits(postsolve_stack);
}

double HPresolve::computeImpliedLowerBound(HighsInt col, HighsInt boundCol,
                                           double boundColValue,
                                           HighsInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern,
                   &lowerBound);
  return lowerBound;
}

double HPresolve::computeImpliedUpperBound(HighsInt col, HighsInt boundCol,
                                           double boundColValue,
                                           HighsInt boundColCoeffPattern) {
  double upperBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   &upperBound);
  return upperBound;
}

double HPresolve::computeWorstCaseLowerBound(HighsInt col, HighsInt boundCol,
                                             double boundColValue,
                                             HighsInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   nullptr, &lowerBound);
  return lowerBound;
}

double HPresolve::computeWorstCaseUpperBound(HighsInt col, HighsInt boundCol,
                                             double boundColValue,
                                             HighsInt boundColCoeffPattern) {
  double upperBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   nullptr, nullptr, &upperBound);
  return upperBound;
}

HPresolve::Result HPresolve::checkOriginalModelBounds() {
  // Perform integer rounding of bounds on integer variables and check
  // for trivial bound violations. Only called in HPresolve::presolve,
  // and before the call to HPresolveInitialSweep::run and
  // HPresolve::initialRowAndColPresolve
  //
  // Backport of upstream HiGHS PR 3272 (issue 3271).  In this version the
  // row activity bounds are summed from the column bounds when okSetInput
  // builds the matrix, so okSetInput calls this first to round the bounds
  // before that build; the call in HPresolve::presolve then only reports a
  // crossing.  A fractional bound on an integer column breaks reductions
  // that assume an integral bound: the coefficient strengthening shifts the
  // row side by delta * col_lower and so cuts off integer points.
  const bool is_mip = mipsolver != nullptr;
  // A model with complementarity pairs and no integer column reaches the
  // MIP solver with an empty integrality vector: nothing to round.
  const bool has_integrality = !model->integrality_.empty();
  assert(!is_mip || has_integrality || hasComplementarity());
  for (HighsInt iCol = 0; iCol < model->num_col_; iCol++) {
    if (is_mip && has_integrality &&
        model->integrality_[iCol] != HighsVarType::kContinuous) {
      // Perform integer rounding of bounds on integer variables
      model->col_lower_[iCol] =
          std::ceil(model->col_lower_[iCol] - primal_feastol);
      model->col_upper_[iCol] =
          std::floor(model->col_upper_[iCol] + primal_feastol);
    }
    // Check for trivial primal infeasibility
    if (model->col_lower_[iCol] > model->col_upper_[iCol])
      return Result::kPrimalInfeasible;
  }
  // Check for trivial primal infeasibility in rows
  for (HighsInt iRow = 0; iRow < model->num_row_; iRow++) {
    if (model->row_lower_[iRow] > model->row_upper_[iRow])
      return Result::kPrimalInfeasible;
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::initialRowAndColPresolve(
    HighsPostsolveStack& postsolve_stack) {
  // do a full scan over the rows as the singleton arrays and the changed row
  // arrays are not initialized, also unset changedRowFlag so that the row will
  // be added to the changed row vector when it is changed after it was
  // processed
  {
    BEERS_PHASE_SCOPE(kPhInitRow);
    for (HighsInt row = 0; row != model->num_row_; ++row) {
      if (rowDeleted[row]) continue;
      HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
      changedRowFlag[row] = false;
    }
  }

  // same for the columns
  BEERS_PHASE_SCOPE(kPhInitCol);
  for (HighsInt col = 0; col != model->num_col_; ++col) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        col, kColLoopTimeCheckInterval, "the initial column sweep"));
    if (colDeleted[col]) continue;
    // round and update bounds
    if (model->integrality_[col] != HighsVarType::kContinuous)
      HPRESOLVE_CHECKED_CALL(
          changeColBounds(col, model->col_lower_[col], model->col_upper_[col]));
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
    changedColFlag[col] = false;
  }

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::fastPresolveLoop(
    HighsPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.fastLoop);
  BEERS_PHASE_SCOPE(kPhFastLoop);
  ++complTiming.fastLoopCalls;
  do {
    ++complTiming.fastLoopIters;
    storeCurrentProblemSize();

    {
      ComplTimeScope s(complTiming.rowSingletonsT);
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedRowsT);
      HPRESOLVE_CHECKED_CALL(presolveChangedRows(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.doubletonEqT);
      HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.colSingletonsT);
      HPRESOLVE_CHECKED_CALL(presolveColSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedColsT);
      HPRESOLVE_CHECKED_CALL(presolveChangedCols(postsolve_stack));
    }

    complTightenProgress = 0;
    if (!model->bilevel_.pairs.empty() ||
        !model->bilevel_.row_pairs.empty())
      HPRESOLVE_CHECKED_CALL(complementarityBoundTighten(postsolve_stack));

    // keep looping while the complementarity pass makes progress: its bound
    // commits and pair releases do not delete rows/cols by themselves, so
    // the size-based condition alone would stop before the generic passes
    // (which run first in the next round) get to exploit them -- and vice
    // versa their propagation feeds the next tightening round.
  } while (problemSizeReduction() > 0.01 || complTightenProgress > 0);

  return Result::kOk;
}

// --- C2 scratch fixpoint FBBT ----------------------------------------------
// Local (never committed) bound arrays over ALL non-deleted columns,
// members included, seeded from the committed hard bounds, plus per-row
// activity bounds from the scratch bounds.  impliedRowBounds is NOT used
// for this pass: it tracks committed/implied state and by design carries
// nothing for members.
void HPresolve::complScratchFbbt(ComplScratchBounds& scratch) {
  // The scratch object is reused across calls (member scratch): reset the
  // validity flag so a call that skips the pass leaves it invalid, exactly
  // like a freshly constructed instance.
  scratch.valid = false;
  const HighsInt fbbtRounds = complFbbtRounds();
  if (fbbtRounds > 0 && complFbbtDried) ++complTiming.fbbtDriedSkips;
  if (fbbtRounds > 0 && !complFbbtDried) {
    // Per-call work limit: the pass visits each nonzero once per activity
    // pass (K + 1 of them) and once per tighten round (K), so huge models
    // skip it and keep the cheap one-level certificates.
    const double estWork = (2.0 * fbbtRounds + 1.0) * (double)numNonzeros();
    if (estWork > kComplFbbtBudget) {
      ++complTiming.fbbtSkipped;
    } else {
      const double fbbtStart = complTimingEnabled ? complTiming.now() : 0.0;
      scratch.valid = true;
      complScratchFbbtRounds(scratch, fbbtRounds, nullptr);
      complTiming.fbbtRounds += fbbtRounds;
      if (complTimingEnabled)
        complTiming.fbbt += complTiming.now() - fbbtStart;
    }
  }
}

// The interval rounds of the scratch pass (no budget, latch or timing):
// seed the scratch box from the committed hard bounds, run `rounds` rounds
// of row-based tightening over `rows` (nullptr = every row, in index order),
// then one final activity pass.  With a row list only the listed rows'
// activities are computed (the others keep whatever the arrays held), so a
// caller passing one may read nothing but scratch.lb/ub.
void HPresolve::complScratchFbbtRounds(ComplScratchBounds& scratch,
                                       HighsInt rounds,
                                       const std::vector<HighsInt>* rows) {
  scratch.lb = model->col_lower_;
  scratch.ub = model->col_upper_;
  scratch.actLo.resize(model->num_row_);
  scratch.actHi.resize(model->num_row_);
  scratch.nInfLo.resize(model->num_row_);
  scratch.nInfHi.resize(model->num_row_);
  const HighsInt numIter =
      rows ? static_cast<HighsInt>(rows->size()) : model->num_row_;

  auto computeScratchActivities = [&]() {
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) {
        // Keep deleted-row entries at the values a freshly resized
        // vector would hold (the arrays are reused across calls).
        scratch.actLo[row] = 0.0;
        scratch.actHi[row] = 0.0;
        scratch.nInfLo[row] = 0;
        scratch.nInfHi[row] = 0;
        continue;
      }
      double lo = 0.0, hi = 0.0;
      HighsInt nInfLo = 0, nInfHi = 0;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const double val = nz.value();
        const double lb = scratch.lb[nz.index()];
        const double ub = scratch.ub[nz.index()];
        if (val > 0) {
          if (ub == kHighsInf)
            ++nInfHi;
          else
            hi += val * ub;
          if (lb == -kHighsInf)
            ++nInfLo;
          else
            lo += val * lb;
        } else {
          if (lb == -kHighsInf)
            ++nInfHi;
          else
            hi += val * lb;
          if (ub == kHighsInf)
            ++nInfLo;
          else
            lo += val * ub;
        }
      }
      scratch.actLo[row] = lo;
      scratch.actHi[row] = hi;
      scratch.nInfLo[row] = nInfLo;
      scratch.nInfHi[row] = nInfHi;
    }
  };

  for (HighsInt round = 0; round < rounds; ++round) {
    computeScratchActivities();
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) continue;
      const double rl = model->row_lower_[row];
      const double ru = model->row_upper_[row];
      if (rl == -kHighsInf && ru == kHighsInf) continue;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const HighsInt col = nz.index();
        const double val = nz.value();
        // The column's own contribution to each activity side, from its
        // CURRENT scratch bounds.  The stored activities are from the
        // round start (bounds are tightened in place), which keeps the
        // residuals conservative: a stale activity over-covers, and a
        // bound that is infinite now was infinite at the round start
        // (bounds only shrink), so the n_inf accounting below never
        // under-counts the remaining infinite contributors.
        double cHi, cLo;
        bool cHiInf, cLoInf;
        if (val > 0) {
          cHiInf = scratch.ub[col] == kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.ub[col];
          cLoInf = scratch.lb[col] == -kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.lb[col];
        } else {
          cHiInf = scratch.lb[col] == -kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.lb[col];
          cLoInf = scratch.ub[col] == kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.ub[col];
        }
        // Residual activity of the OTHER columns: finite only when no
        // other contributor is infinite.
        const double resMax = scratch.nInfHi[row] == 0
                                  ? scratch.actHi[row] - cHi
                              : (scratch.nInfHi[row] == 1 && cHiInf)
                                  ? scratch.actHi[row]
                                  : kHighsInf;
        const double resMin = scratch.nInfLo[row] == 0
                                  ? scratch.actLo[row] - cLo
                              : (scratch.nInfLo[row] == 1 && cLoInf)
                                  ? scratch.actLo[row]
                                  : -kHighsInf;
        if (ru != kHighsInf && resMin != -kHighsInf) {
          const double bound = (ru - resMin) / val;
          if (val > 0) {
            double newUb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newUb = std::floor(newUb + primal_feastol);
            scratch.ub[col] = std::min(scratch.ub[col], newUb);
          } else {
            double newLb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newLb = std::ceil(newLb - primal_feastol);
            scratch.lb[col] = std::max(scratch.lb[col], newLb);
          }
        }
        if (rl != -kHighsInf && resMax != kHighsInf) {
          const double bound = (rl - resMax) / val;
          if (val > 0) {
            double newLb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newLb = std::ceil(newLb - primal_feastol);
            scratch.lb[col] = std::max(scratch.lb[col], newLb);
          } else {
            double newUb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newUb = std::floor(newUb + primal_feastol);
            scratch.ub[col] = std::min(scratch.ub[col], newUb);
          }
        }
        // Crossed scratch bounds (empty box) are left as they are: they
        // mean the feasible set is empty, every certificate below is
        // vacuously sound, and the resulting commits reach the existing
        // infeasibility detection inside changeColUpper -- no new commit
        // path is introduced here.
      }
    }
  }
  // Final activity recompute so the row-pair tests below see activities
  // of the fully tightened scratch bounds.
  computeScratchActivities();
}

void HPresolve::pinRowActive(HighsInt row, double bound_val, bool at_upper) {
  if (at_upper)
    model->row_lower_[row] = bound_val;
  else
    model->row_upper_[row] = bound_val;
  // the row is an equality now: drop the inequality's dual sign claim
  // (freeing both sides is always sound; the claim would be invalid
  // when the pin comes from the complementarity certificate)
  changeRowDualLower(row, -kHighsInf);
  changeRowDualUpper(row, kHighsInf);
  markChangedRow(row);
  // a newly created equation must enter the equation set
  // (reinsertEquation only handles rows that are already in it)
  if (eqiters[row] == equations.end())
    eqiters[row] = equations.emplace(rowsize[row], row).first;
}

// Live row scale (max abs coefficient of the row's CURRENT nonzero set),
// needed to margin the certificates the same way HighsDomain::
// propagateComplementarity margins its node-level row-pair certificates
// (docs/propagation_hardening.md item 1).  Recomputed here because presolve
// rewrites rows as it runs.  Caching per row (in the caller-owned
// rowScaleCache) is safe within one tighten call: every fixing committed
// there is bound-only, so a surviving row keeps its coefficients, and
// deleted rows are skipped by the rowDeleted checks at every call site
// before this helper is consulted.  Returns the margin
// eps * max(1, 10 * row_scale).
double HPresolve::complCertMargin(
    HighsInt row, std::unordered_map<HighsInt, double>& rowScaleCache) const {
  double scale;
  auto it = rowScaleCache.find(row);
  if (it != rowScaleCache.end()) {
    scale = it->second;
  } else {
    double maxabsval = 0.0;
    for (const HighsSliceNonzero& nz : getRowVector(row))
      maxabsval = std::max(maxabsval, std::abs(nz.value()));
    scale = std::max(1.0, maxabsval);
    rowScaleCache.emplace(row, scale);
  }
  return primal_feastol * std::max(1.0, 10.0 * scale);
}

// Fresh implied bounds of a column from the rows it appears in, using only
// committed hard bounds of the other columns (Orig variants).  When the
// scratch pass ran, lb/ub are additionally seeded from the scratch bounds
// (clamped with the live hard bounds, which commits made during the
// pair-rule fixpoint may have tightened further); lbHard/ubHard carry the
// scratch-free (pre-C2) certificate alongside, so callers can attribute a
// firing to the scratch pass for the dry-out latch.
//
// NOTE on the scratch floor (`lb = max(lb, scratch.lb[col])` below): it is
// deliberately left UNMARGINED -- and as of 2026-09-21 that is a MEASURED
// decision, not just a modelling one.  scratch.lb/ub are the result of
// multi-round chained propagation through DIFFERENT rows, a recurrence with
// no fixpoint and no defensible per-round error bound; everything else in
// complementarityBoundTighten reads a SINGLE row's activity or one-hop
// residual and is margined below.  Adding even the smallest margin of the
// complCertMargin family to the floor flips ALL 262403 scratch-only
// col-slack-zero commits on the curated set (their decisive residual is
// exactly 0.0 and the minimum margin is 10x the rule's eps), while flipping
// nothing else -- it would delete the dominant rule, not harden it.
// (measured amplification: docs/propagation_hardening.md)
void HPresolve::complFreshImpliedBounds(
    HighsInt col, const ComplScratchBounds& scratch,
    std::unordered_map<HighsInt, double>& rowScaleCache, double& lb,
    double& ub, double& lbHard, double& ubHard) {
  lb = model->col_lower_[col];
  ub = model->col_upper_[col];
  if (scratch.valid) {
    lb = std::max(lb, scratch.lb[col]);
    ub = std::min(ub, scratch.ub[col]);
  }
  lbHard = model->col_lower_[col];
  ubHard = model->col_upper_[col];
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos]) {
    const HighsInt row = Arow[pos];
    const double val = Avalue[pos];
    if (rowDeleted[row]) continue;
    const double rowLower = model->row_lower_[row];
    const double rowUpper = model->row_upper_[row];
    // Outward margin for this one-hop candidate: the residual sum
    // amplifies feastol-level errors in the row's OTHER members by their
    // coefficients (row_scale), and dividing by val amplifies again when
    // val is small relative to them -- the textbook big-M shape the module
    // doc's intro warns about. Same margin family as the node-level
    // certificate (feastol * max(1, 10*row_scale)), scaled by 1/|val|
    // because this candidate is a per-column bound rather than a row
    // activity.
    const double margin = complCertMargin(row, rowScaleCache) / std::fabs(val);
    if (val > 0) {
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    } else {
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    }
  }
}

// bilevel_presolve_compl_prescan (default ON): up-front complementarity
// infeasibility prescan.  Off restores the pre-prescan behaviour exactly
// (the pass is read-only, so off == on on every feasible model).

// BEERS_DEBUG_PRESCAN: print the certificate whenever the prescan fires.
static bool complPrescanLog() {
  static const bool v = getenv("BEERS_DEBUG_PRESCAN") != nullptr;
  return v;
}

// ---------------------------------------------------------------------------
// Up-front complementarity infeasibility prescan.
//
// PROOF.  A column pair (s, lambda) with reference bound bv and side
// at_upper states  residual(s) * lambda == 0  with residual(s) >= 0,
// lambda >= 0, where residual(s) = at_upper ? bv - value(s)
//                                           : value(s) - bv.
// complFreshImpliedBounds derives, from the current hard column boxes by
// ONE-HOP row residual arithmetic carrying the standard scale-aware outward
// margin (complCertMargin), bounds valid at every feasible point of the
// linear relaxation -- hence at every feasible point of the complementarity
// problem, which is a subset of it.  If those bounds give
//        residual(s) >= r_lb > eps   AND   lambda >= lb_l > eps,
// then residual(s) * lambda > 0 at every feasible point, so there is none:
// the model is infeasible.  Row pairs use the row's tracked activity bounds
// (getSumUpper/getSumLower, same margin) as the residual certificate, which
// is the certificate the tighten fixpoint's `nonbinding` rule already uses.
//
// This conjunction is exactly what the tighten fixpoint's two one-sided
// rules each see half of ("residual provably positive => lambda := 0";
// "lambda provably positive => pin s at bv"): the fixpoint commits the first
// and only reaches the contradiction once that commit has propagated into
// some row's activity bounds -- and it only runs at all AFTER
// initialRowAndColPresolve, the single most expensive pass on dense KKT
// models.  The prescan runs before it and returns immediately.
//
// READ-ONLY BY CONSTRUCTION: no changeCol*/changeRow*/postsolve call, no
// bound write, no deletion.  A run in which it does not fire is therefore
// bit-identical to a run without it -- the only observable difference is the
// verdict on models it proves infeasible.
//
// Cheap side first: lambda's implied lower bound is scanned before the
// primal side, so the (much more common) pairs with a vacuous dual bound
// cost one column scan rather than two.
// --- Early free-dual upper bounds (C3's free-dual half) --------------------
// The follower's FREE duals -- lambda_r of the '=' LL rows, published by the
// front end as HighsBilevelAnnotations::follower_free_duals -- belong to no
// complementarity pair, so commitMemberUb never bounds them.  The front
// end's former stationarity FBBT (C3) did, and on instances whose follower
// stationarity system is infeasible on its own (square47_50_50,
// square41_50_50) those bounds are what let complInfeasiblePrescan prove
// Infeasible BEFORE initialRowAndColPresolve, the most expensive pass on a
// dense KKT model.  Committing them inside complementarityBoundTighten is
// too late for that (it runs after the sweep), hence this pass, placed
// right before the prescan.
//
// SCOPE: the scratch interval rounds run over the rows that contain an
// annotated free dual only (the stationarity rows they sit in), so the cost
// is that block's nonzeros, not the whole model's (27.5M nonzeros on
// square47_50_50 -- over the full pass's budget -- vs 175k).  K is the same
// BEERS_COMPL_FBBT_ROUNDS (default 2; 0 disables this pass too), and the
// same work budget applies to the SCOPED nonzeros.
//
// COMMIT: finite scratch upper bounds, hard, tighten-only, C3's outward
// margin and cap, clamped to the column's lb.  Unlike commitMemberUb there
// is NO "<= eps" skip: for a member that band belongs to the lambda := 0
// rule, which fixes the dual and retires its pair; a free dual has no pair
// and no rule owns the band, so skipping it would drop exactly the bounds
// that matter (every one of the 43 on square47_50_50 is ub = 0).
//
// WHO IS NEVER TOUCHED: bound duals (mu).  The list holds row duals only,
// so the FIXED-side mu of a duality-fixed follower variable (lb = 0, the one
// multiplier that absorbs that variable's reduced cost and must stay free
// above: the fast0507_0_100 / vpphard_50_50 false-Infeasible class) is
// excluded by construction.  The "primal side resolved" skip of the member
// commit is moot here: a free dual has no pair, hence no primal side.
//
// Validity: scratch bounds hold at every feasible point of the model this
// presolve run was handed (the pass runs before any of its reductions), so
// each committed bound is a valid inequality there; the annotation only
// selects which ones to keep.
HPresolve::Result HPresolve::complFreeDualUbPass(
    HighsPostsolveStack& postsolve_stack) {
  // Part of the complementarity tightening (bilevel_presolve_compl_tightening).
  if (!options->bilevel_presolve_compl_tightening) return Result::kOk;
  if (complFreeDualOrig_.empty()) return Result::kOk;
  if (model->bilevel_.pairs.empty() && model->bilevel_.row_pairs.empty())
    return Result::kOk;
  const HighsInt rounds = complFbbtRounds();
  if (rounds <= 0) return Result::kOk;
  const double t0 = complTiming.now();
  const HighsInt numOrig = static_cast<HighsInt>(complFreeDualOrig_.size());

  // Live annotated columns, mapped through the cumulative postsolve stack
  // (valid in every presolve round, restarts included).
  std::vector<HighsInt> cols;
  for (HighsInt col = 0; col < model->num_col_; ++col) {
    if (colDeleted[col] || isComplMember(col)) continue;
    const HighsInt oc = postsolve_stack.getOrigColIndex(col);
    if (oc >= 0 && oc < numOrig && complFreeDualOrig_[oc]) cols.push_back(col);
  }
  if (cols.empty()) return Result::kOk;

  // Scope: every row an annotated column appears in, in index order.
  std::vector<uint8_t> inScope(model->num_row_, 0);
  for (const HighsInt col : cols)
    for (const HighsSliceNonzero& nz : getColumnVector(col))
      inScope[nz.index()] = 1;
  std::vector<HighsInt> rows;
  double scopedNnz = 0.0;
  for (HighsInt row = 0; row < model->num_row_; ++row)
    if (inScope[row] && !rowDeleted[row]) {
      rows.push_back(row);
      scopedNnz += rowsize[row];
    }
  if ((2.0 * rounds + 1.0) * scopedNnz > kComplFbbtBudget) {
    ++complTiming.freeDualBudgetSkips;
    complTiming.freeDualPassT += complTiming.now() - t0;
    return Result::kOk;
  }

  ComplScratchBounds scratch;
  complScratchFbbtRounds(scratch, rounds, &rows);

  HighsInt committed = 0;
  for (const HighsInt col : cols) {
    const double s = scratch.ub[col];
    if (!(s < kHighsInf) || s > kComplMemberUbCap) continue;
    double safeUb = s + kComplMemberUbMargin * (1.0 + std::fabs(s));
    if (safeUb < model->col_lower_[col]) safeUb = model->col_lower_[col];
    if (!(safeUb < model->col_upper_[col])) continue;
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, safeUb));
    ++committed;
  }
  complTiming.freeDualUbCommits += committed;
  complTiming.freeDualPassT += complTiming.now() - t0;
  return Result::kOk;
}

HPresolve::Result HPresolve::complInfeasiblePrescan() {
  if (!options->bilevel_presolve_compl_prescan) return Result::kOk;
  if (model->bilevel_.pairs.empty() && model->bilevel_.row_pairs.empty())
    return Result::kOk;
  const double eps = primal_feastol;
  // Deliberately INVALID scratch: the prescan uses only the one-hop
  // certificates, never the multi-round chained scratch bounds whose
  // unmargined floor is a documented open gap (see complFreshImpliedBounds).
  ComplScratchBounds noScratch;
  noScratch.valid = false;
  std::unordered_map<HighsInt, double> rowScaleCache;
  double lb_l, ub_l, lbHard_l, ubHard_l;
  double lb_s, ub_s, lbHard_s, ubHard_s;

  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    if (s_col < 0 || s_col >= model->num_col_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    // pair already resolved on the dual side (same skip as the fixpoint)
    if (model->col_upper_[lam_col] <= eps) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;  // dual not provably positive
    complFreshImpliedBounds(s_col, noScratch, rowScaleCache, lb_s, ub_s,
                            lbHard_s, ubHard_s);
    const double r_lb = pair.at_upper ? pair.bound_val - ub_s
                                      : lb_s - pair.bound_val;
    if (r_lb > eps) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE colpair s=%d lam=%d at_upper=%d bv=%g "
                "r_lb=%g lam_lb=%g s_box=[%g,%g] lam_box=[%g,%g]\n",
                (int)s_col, (int)lam_col, (int)pair.at_upper, pair.bound_val,
                r_lb, lb_l, model->col_lower_[s_col], model->col_upper_[s_col],
                model->col_lower_[lam_col], model->col_upper_[lam_col]);
      return Result::kPrimalInfeasible;
    }
  }

  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first, lam_col = pair.second;
    if (row < 0 || row >= model->num_row_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (model->col_upper_[lam_col] <= eps) continue;  // already resolved
    const double bv =
        pair.at_upper ? model->row_upper_[row] : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;
    const double margin = complCertMargin(row, rowScaleCache);
    const bool nonbinding =
        pair.at_upper
            ? impliedRowBounds.getSumUpper(row) < bv - margin
            : impliedRowBounds.getSumLower(row) > bv + margin;
    if (nonbinding) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE rowpair row=%d lam=%d at_upper=%d bv=%g "
                "sumLo=%g sumUp=%g margin=%g lam_lb=%g\n",
                (int)row, (int)lam_col, (int)pair.at_upper, bv,
                (double)impliedRowBounds.getSumLower(row),
                (double)impliedRowBounds.getSumUpper(row), margin, lb_l);
      return Result::kPrimalInfeasible;
    }
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::complementarityBoundTighten(
    HighsPostsolveStack& postsolve_stack) {
  // Accumulate this call's wall time on every return path.
  struct ComplTimeGuard {
    std::chrono::steady_clock::time_point t0 =
        std::chrono::steady_clock::now();
    ~ComplTimeGuard() {
      hpresolve_compl_time_global +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
              .count();
    }
  } _compl_time_guard;
  if (!options->bilevel_presolve_compl_tightening)
    return complementarityReleaseTail(postsolve_stack);
  const double eps = primal_feastol;

  // Complementarity bound tightening over the registered pairs, iterated to a
  // fixpoint.  All certificates are *fresh* interval arithmetic over the
  // current committed hard bounds -- never the stored implied bounds
  // (implColLower/Upper), which are soft, may be stale, and are not
  // maintained for members at all.
  //
  // Deductions per pair (s, lam), all sound for the complementarity problem:
  //   1. a side provably zero      -> commit it (pure primal certificate);
  //   2. a side provably positive  -> the partner must be zero;
  //   3. row pairs: residual provably positive (row can never bind) -> dual
  //      is zero; residual provably zero or dual provably positive -> pin the
  //      row active (equality), which resolves the pair.
  // Every fixing shrinks a hard bound, which strengthens the residual bounds
  // of the remaining pairs -- hence the fixpoint loop.
  //
  // Scratch-fixpoint upgrade (spec component C2): before the pair-rule
  // fixpoint each call runs K rounds (BEERS_COMPL_FBBT_ROUNDS, default 2,
  // 0 = old behaviour) of plain row-based interval tightening over SCRATCH
  // copies of the hard bounds, to see through *member* columns (whose implied
  // bounds are never recorded).  Scratch bounds are valid inequalities for
  // every feasible point of the relaxation -- exactly the strength the pair
  // rules need -- but must NEVER be committed as implied or hard bounds:
  // recording them for a member re-opens the door the changeImplCol* guard
  // closed.  The scratch arrays are local to this call and feed nothing but
  // the certificate tests below.  Commits made inside the do/while are not
  // folded back into the scratch state; a scratch certificate stays valid
  // because commits only shrink the feasible set, and fastPresolveLoop
  // re-enters this function (recomputing scratch) while progress is made.
  // (history + motivating instances: docs/ll_presolve_spec.md)

  // --- C2 scratch fixpoint FBBT (see complScratchFbbt) ---------------------
  // Member scratch, reused across calls to avoid the per-call allocations
  // (complScratchFbbt rebuilds/invalidates it; same semantics as a local).
  ComplScratchBounds& scratch = complScratch_;
  complScratchFbbt(scratch);

  // --- Finite member upper bounds, committed (C3 in presolved space) ------
  // The front end used to run an interval FBBT over the stationarity rows
  // and commit every finite lambda/mu upper bound onto the KKT model before
  // it was handed over (LLPresolve::lambda_fbbt_commit, "C3").  That is a
  // presolve of the REFORMULATED model, so it lives here now: the scratch
  // pass above is the same interval arithmetic over ALL rows, and its
  // finite upper bounds on the pairs' DUAL members are committed as HARD
  // bounds.  Upper bounds only, tighten-only, in presolved units, with C3's
  // margin and cap.
  //
  // MEMBERS ONLY here.  C3 bounded every dual column; its other half --
  // the free duals of '=' LL rows -- is committed by complFreeDualUbPass,
  // before the initial sweep, where it matters.  The fixed-side mu stays
  // free by design (see the scope notes below and that pass).
  //
  // THIS IS NOT the forbidden "record a scratch bound as an implied bound"
  // (the class comment above, and the changeImplCol* guard): the hazard
  // there is IMPLIED bounds, which drive implied-free substitution and
  // could relocate a member's zero.  A hard bound drives no substitution;
  // it is a valid inequality at every feasible point (scratch bounds are),
  // and it is exactly the kind of bound the front end handed over before
  // this moved here.  Hard bounds on members are explicitly allowed
  // (colComplMember).
  //
  // Scope notes:
  //   * the <= eps band is left alone: there the lambda := 0 rule below
  //     owns the decision (it fixes and retires the pair);
  //   * C3's fixed-side-mu exemption (the mu that alone absorbs a fixed
  //     follower's reduced cost must stay free, the fast0507 / vpphard
  //     wrong-Infeasible class): a pair whose PRIMAL side is already
  //     resolved -- y pinned at the pair's reference bound, or a row pair's
  //     row pinned active -- is skipped.  When the FRONT END fixes y (duality
  //     fixing) the pair is never registered at all; when a presolve pass
  //     pins y, the pair stays registered until the release at the end of
  //     this function / in shrinkProblem, and committing a finite ub on its
  //     dual in that window is exactly the configuration C3 guarded;
  //   * a commit counts as progress (fastPresolveLoop re-enters, scratch
  //     is recomputed over the tighter box) unless it only shaves dust, and
  //     it keeps the dry-out latch open -- a pass that commits paid.
  HighsInt memberUbCommitted = 0;
  bool memberUbProgress = false;
  if (scratch.valid) {
    auto commitMemberUb = [&](HighsInt col) -> Result {
      if (col < 0 || colDeleted[col]) return Result::kOk;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap) return Result::kOk;
      if (s <= eps) return Result::kOk;
      double safeUb = s + kComplMemberUbMargin * (1.0 + std::fabs(s));
      // Never below the column's own lower bound (scratch dust on a
      // sign-constrained dual reads as "pinned at its lb").
      if (safeUb < model->col_lower_[col]) safeUb = model->col_lower_[col];
      const double ub = model->col_upper_[col];
      if (!(safeUb < ub)) return Result::kOk;
      HPRESOLVE_CHECKED_CALL(changeColUpper(col, safeUb));
      ++memberUbCommitted;
      if (ub >= kHighsInf ||
          ub - safeUb > kComplMemberUbProgressTol * (1.0 + std::fabs(ub)))
        memberUbProgress = true;
      return Result::kOk;
    };
    // Would commitMemberUb tighten `col`?  (Counts the commits the
    // resolved-primal-side skip suppresses; diagnostic only.)
    auto wouldCommit = [&](HighsInt col) {
      if (col < 0 || colDeleted[col]) return false;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap || s <= eps) return false;
      double safeUb = s + kComplMemberUbMargin * (1.0 + std::fabs(s));
      if (safeUb < model->col_lower_[col]) safeUb = model->col_lower_[col];
      return safeUb < model->col_upper_[col];
    };
    for (const auto& pair : model->bilevel_.pairs) {
      if (complPrimalSideResolved(pair)) {
        if (wouldCommit(pair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      HPRESOLVE_CHECKED_CALL(commitMemberUb(pair.second));
    }
    for (const auto& rpair : model->bilevel_.row_pairs) {
      const HighsInt row = rpair.first;
      bool resolved = row < 0 || rowDeleted[row];
      if (!resolved) {
        // row pinned ACTIVE at the pair's reference side
        const double bv = rpair.at_upper ? model->row_upper_[row]
                                         : model->row_lower_[row];
        resolved = bv > -kHighsInf && bv < kHighsInf &&
                   (rpair.at_upper
                        ? model->row_lower_[row] >= bv - primal_feastol
                        : model->row_upper_[row] <= bv + primal_feastol);
      }
      if (resolved) {
        if (wouldCommit(rpair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      HPRESOLVE_CHECKED_CALL(commitMemberUb(rpair.second));
    }
    complTiming.memberUbCommits += memberUbCommitted;
    if (memberUbProgress) ++complTightenProgress;
  }

  // Scratch activity bounds of a row (whole-row versions for the row-pair
  // tests): finite only when the pass ran and no contributor is infinite.
  auto scratchRowActLo = [&](HighsInt row) {
    return scratch.valid && scratch.nInfLo[row] == 0 ? scratch.actLo[row]
                                                     : -kHighsInf;
  };
  auto scratchRowActHi = [&](HighsInt row) {
    return scratch.valid && scratch.nInfHi[row] == 0 ? scratch.actHi[row]
                                                     : kHighsInf;
  };

  // Per-fixing evidence log (BEERS_COMPL_FBBT_LOG), original model indices.
  auto logFix = [&](const char* rule, HighsInt col, HighsInt row = -1) {
    if (!complFbbtLog()) return;
    fprintf(stderr, "[compl-tighten] rule=%s origCol=%d origRow=%d\n", rule,
            col >= 0 ? (int)postsolve_stack.getOrigColIndex(col) : -1,
            row >= 0 ? (int)postsolve_stack.getOrigRowIndex(row) : -1);
  };

  // Whether the current tighten call fired at least one rule off a
  // certificate only the scratch pass supplied (the same rule evaluated on
  // the hard-bound certificate would not have fired).  Feeds the
  // complFbbtDried dry-out latch: a scratch pass that changed no decision
  // is not re-run on the remaining tighten calls of this presolve run.
  bool scratchPaid = false;

  // Per-call cache for the scale-aware certificate margin (complCertMargin);
  // see its definition for the live-row-scale rationale and why per-call
  // caching is safe.  Member storage, cleared here so each call still starts
  // from an empty cache (the per-call safety argument is unchanged).
  std::unordered_map<HighsInt, double>& rowScaleCache = complRowScaleCache_;
  rowScaleCache.clear();

  // Fresh implied bounds of a column (complFreshImpliedBounds carries the
  // full soundness contract, including the deliberately unmargined scratch
  // floor): lb/ub see the scratch bounds, lbHard/ubHard carry the
  // scratch-free (pre-C2) certificate for the dry-out latch attribution.
  auto freshImpliedBounds = [&](HighsInt col, double& lb, double& ub,
                                double& lbHard, double& ubHard) {
    complFreshImpliedBounds(col, scratch, rowScaleCache, lb, ub, lbHard,
                            ubHard);
  };

  BEERS_PHASE_SCOPE(kPhComplTighten);
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  ++complTiming.tightenCalls;

  size_t numFixed;
  do {
    numFixed = 0;
    ++complTiming.tightenRounds;

    for (const auto& pair : model->bilevel_.pairs) {
      const HighsInt s_col = pair.first, lam_col = pair.second;
      // Skip pairs already resolved or with an eliminated member
      if (colDeleted[s_col] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;
      // The s-side residual is `first`'s distance from the pair's reference
      // bound (see HighsComplementarityPair): value - bound_val for a
      // lower-side pair, bound_val - value for an upper-side one.  With a
      // materialized slack every eps test below was a bare eps on the slack
      // VALUE; the residual is that same quantity, so bare eps on the
      // residual reproduces the historic arithmetic exactly.
      const double bv = pair.bound_val;
      // s side pinned AT the reference bound: residual identically zero,
      // pair resolved.  (bv == 0 reduces to the historic ub<=eps && lb>=-eps.)
      if (model->col_upper_[s_col] <= bv + eps &&
          model->col_lower_[s_col] >= bv - eps)
        continue;

      double lb_s, ub_s, lb_l, ub_l;
      double lbHard_s, ubHard_s, lbHard_l, ubHard_l;
      freshImpliedBounds(s_col, lb_s, ub_s, lbHard_s, ubHard_s);
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      // Implied bounds of the RESIDUAL from the implied bounds of the column.
      const double r_lb = pair.at_upper ? bv - ub_s : lb_s - bv;
      const double r_ub = pair.at_upper ? bv - lb_s : ub_s - bv;
      const double rHard_lb = pair.at_upper ? bv - ubHard_s : lbHard_s - bv;
      const double rHard_ub = pair.at_upper ? bv - lbHard_s : ubHard_s - bv;
      // Pinning the s side "residual = 0" means pinning the column AT the
      // reference bound: cap its far side at bv.
      auto pinAtBound = [&]() -> Result {
        return pair.at_upper ? changeColLower(s_col, bv)
                             : changeColUpper(s_col, bv);
      };
      // The model bound on the NEAR side of the reference bound must already
      // agree before we pin (mirror of the historic col_lower >= -eps guard).
      const bool near_side_ok = pair.at_upper
                                    ? model->col_upper_[s_col] <= bv + eps
                                    : model->col_lower_[s_col] >= bv - eps;

      if (ub_l <= eps) {
        // dual provably zero
        scratchPaid = scratchPaid || ubHard_l > eps;
        logFix("col-dual-zero", lam_col);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (r_ub <= eps && near_side_ok) {
        // residual provably zero: pin the s side at its reference bound
        scratchPaid = scratchPaid || rHard_ub > eps;
        logFix("col-slack-zero", s_col);
        HPRESOLVE_CHECKED_CALL(pinAtBound());
        ++numFixed;
      } else if (r_lb > eps) {
        // residual provably positive (the column can never reach its
        // reference bound -- for an upper-side pair this includes a model
        // upper bound tightened strictly inside bound_val): dual must be
        // zero.  changeColUpper marks all rows containing lam_col as
        // changed, so the next presolveChangedRows pass propagates further.
        scratchPaid = scratchPaid || rHard_lb <= eps;
        logFix("col-slack-pos", lam_col);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (lb_l > eps) {
        // dual provably positive: the s side must sit at its reference
        // bound.  For a CONSTRAINT/VAR_UB pair this pins the row/upper bound
        // active; for a Tier-1 VAR_LB pair (s_col == y_j, bv == 0) it fixes
        // y_j = 0.  A crossing with a hard bound strictly inside bv is
        // caught as primal infeasibility inside changeColUpper/Lower.
        scratchPaid = scratchPaid || lbHard_l <= eps;
        logFix("col-dual-pos", s_col);
        HPRESOLVE_CHECKED_CALL(pinAtBound());
        ++numFixed;
      }
    }

    // Row-based pairs (row_i, lambda_i): the "slack" is the row residual
    // from the pair's OWN reference side.  The side is the pair's explicit
    // at_upper; the reference bound is read LIVE from that side of the row
    // (presolve legitimately rewrites member-row bounds -- substitution
    // shifts, scaling -- and every rewrite moves bound and activity
    // consistently; see HighsComplementarityRowPair).
    for (const auto& pair : model->bilevel_.row_pairs) {
      const HighsInt row = pair.first;
      const HighsInt lam_col = pair.second;
      if (rowDeleted[row] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;  // resolved
      const double bv = pair.at_upper ? model->row_upper_[row]
                                      : model->row_lower_[row];
      // Validation only: the reference side must have stayed finite (member
      // rows are only rewritten by affine-consistent transforms, which
      // preserve finiteness).
      if (bv <= -kHighsInf || bv >= kHighsInf) continue;
      // Resolved when the row is pinned active AT THIS PAIR'S side (its far
      // bound has reached bv): the residual is then identically zero and the
      // pair holds for any dual.  For a one-sided row this is exactly
      // isEquation(row) -- the historic test -- but stated per pair, so a
      // ranged row pinned at its OTHER side does not wrongly release this
      // one.
      if (pair.at_upper ? model->row_lower_[row] >= bv - eps
                        : model->row_upper_[row] <= bv + eps)
        continue;

      // dual provably zero from its own rows (stationarity arithmetic)
      double lb_l, ub_l, lbHard_l, ubHard_l;
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      if (ub_l <= eps) {
        scratchPaid = scratchPaid || ubHard_l > eps;
        logFix("row-dual-zero", lam_col, row);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably positive (row can never bind) -> dual is zero.
      // Once lambda_i is fixed the row may be removed as redundant (see
      // rowPresolve), dropping the pair.  Two certificates are consulted:
      // the tracked activity bounds (getSumUpper/Lower; live, so they see
      // commits made earlier in this fixpoint) and, when the scratch pass
      // ran, the scratch-bound activities (which see through member columns
      // the tracked state is blind to).  With K=0 only the former apply.
      //
      // The TRACKED half gets the scale-aware margin (docs/
      // propagation_hardening.md item 1): a bare eps chains with the
      // column-pair deduction into excluding eps-complementary optima on
      // big-M-coefficient rows, and unlike the node-level twin this fixing
      // is PERMANENT.  The SCRATCH half is deliberately left at bare `eps`:
      // a SINGLE row's scale cannot bound multi-row chained error, so
      // margining it would launder an underivable error through a margin
      // that looks rigorous but is not -- the same honest open gap as the
      // scratch floor in freshImpliedBounds.
      // (review history: docs/propagation_hardening.md)
      const double margin = complCertMargin(row, rowScaleCache);
      bool nonbinding = false;
      bool nonbindingScratch = false;
      if (pair.at_upper) {
        if (impliedRowBounds.getSumUpper(row) < bv - margin)
          nonbinding = true;  // upper side: max activity below the bound
        else if (scratchRowActHi(row) < bv - eps)
          nonbinding = nonbindingScratch = true;
      } else {
        if (impliedRowBounds.getSumLower(row) > bv + margin)
          nonbinding = true;  // lower side: min activity above the bound
        else if (scratchRowActLo(row) > bv + eps)
          nonbinding = nonbindingScratch = true;
      }
      if (nonbinding) {
        scratchPaid = scratchPaid || nonbindingScratch;
        logFix("row-nonbinding", lam_col, row);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably zero (row always binds; pinning changes nothing
      // feasible), or dual provably positive (the row must bind): pin the row
      // active at the pair's reference side.  The equality resolves the pair
      // -- the release sweep drops it, or remapComplementarityPairs reports
      // a survivor as "row primal active".
      //
      // `lb_l > eps` compares against lam_col's OWN freshImpliedBounds
      // output, which already carries its own margin -- that half of this OR
      // is hardened.  The `getSum*Orig`/`scratchRowAct*` half is DELIBERATELY
      // LEFT AT BARE `eps`: unlike nonbinding (a robust-GAP claim), this is a
      // near-EQUALITY claim against a value the row constraint itself already
      // bounds activity by, and widening it would demand activity provably
      // OVERSHOOT its own row limit.  Left as future work alongside the
      // scratch-floor gap rather than shipped unverified.
      // (full deliberation: docs/propagation_hardening.md)
      bool pinActive = false;
      if (pair.at_upper) {
        if (lb_l > eps ||
            impliedRowBounds.getSumLowerOrig(row) >= bv - eps ||
            scratchRowActLo(row) >= bv - eps) {
          scratchPaid =
              scratchPaid ||
              (lbHard_l <= eps &&
               impliedRowBounds.getSumLowerOrig(row) < bv - eps);
          pinActive = true;
        }
      } else {
        if (lb_l > eps ||
            impliedRowBounds.getSumUpperOrig(row) <= bv + eps ||
            scratchRowActHi(row) <= bv + eps) {
          scratchPaid =
              scratchPaid ||
              (lbHard_l <= eps &&
               impliedRowBounds.getSumUpperOrig(row) > bv + eps);
          pinActive = true;
        }
      }
      if (pinActive) {
        logFix("row-pin-active", lam_col, row);
        pinRowActive(row, bv, pair.at_upper);
        ++numFixed;
      }
    }
    complTightenProgress += (HighsInt)numFixed;
  } while (numFixed > 0);

  // Dry-out: a scratch pass whose certificates fired nothing the one-level
  // machinery would not also have fired is not recomputed on the remaining
  // tighten calls of this run (measured: the dense xu KKT models pay
  // seconds across 6 calls for zero decisions).  Paying passes keep the
  // latch open, so the general*-class cascades are unaffected.
  if (scratch.valid && !scratchPaid && memberUbCommitted == 0)
    complFbbtDried = true;

  if (complTimingEnabled) complTiming.tighten += complTiming.now() - timeStart;

  return complementarityReleaseTail(postsolve_stack);
}

HPresolve::Result HPresolve::complementarityReleaseTail(
    HighsPostsolveStack& postsolve_stack) {
  // bilevel_presolve_compl_redundancy (default ON): vacuous-dual redundancy release.
  // Runs after the resolution fixpoint (its certificates only get stronger
  // as bounds commit) and before the release sweep, which then drops the
  // pairs whose lambdas it fixed.  Progress is folded into
  // complTightenProgress so fastPresolveLoop lets the generic reductions
  // cascade on the released columns/rows.
  {
    ComplTimeScope redundancyScope(complTiming.redundancy);
    size_t redundancyFixed = 0;
    HPRESOLVE_CHECKED_CALL(
        complRedundancyRelease(postsolve_stack, redundancyFixed));
    complTightenProgress += (HighsInt)redundancyFixed;
    complTiming.redundancyReleases += (int64_t)redundancyFixed;
  }

  // Release the pairs that the passes above (or any generic reduction) have
  // resolved, so that the surviving sides become ordinary columns/rows again.
  const double timeRelease = complTimingEnabled ? complTiming.now() : 0.0;
  const size_t pairsBefore = model->bilevel_.pairs.size() +
                             model->bilevel_.row_pairs.size();
  HPRESOLVE_CHECKED_CALL(releaseResolvedComplementarityPairs());
  complTightenProgress +=
      (HighsInt)(pairsBefore - model->bilevel_.pairs.size() -
                 model->bilevel_.row_pairs.size());
  if (complTimingEnabled)
    complTiming.release += complTiming.now() - timeRelease;

  return Result::kOk;
}

// bilevel_presolve_compl_redundancy (default ON since c5-redundancy-300):
// vacuous-dual pair redundancy release; off restores the pre-C5 behaviour
// for A/B.
//
// Evidence (434 curated, -t 300, -j 1, same binary with the gate toggled):
// 329 vs 328 solved, geomean 0.77 vs 0.78 at both shifts, 0 objective
// disagreements.  Fired on 40 instances, 36 timing-neutral; sorrell3
// 63.5->2.6s and 16.8->1.9s (all pairs released, reaching CPLEX's reduced
// model size), n3seq24_0_100 newly solved.  One known regression:
// cvs16r128-89_0_100 0.5->2.0s, where only 16 of 4,633 pairs are
// certifiable and the certificate scan repeats every fastPresolveLoop
// iteration -- the fix is a dirty-set scan (re-examine only pairs whose
// lambda column/rows changed), NOT a dry-pass latch, which would forfeit
// releases that later bound commits make certifiable.

// Vacuous-dual redundancy release (bilevel_presolve_compl_redundancy, default ON).
//
// CERTIFICATE.  A pair (s, lambda) -- column- or row-based -- is released by
// fixing lambda := 0 when every feasible point P of the CURRENT
// pair-constrained model maps to a feasible point P' with identical values
// on every column except lambda, an optional free helper column z, and one
// designated cost-0 column-singleton absorber w per equality row, such that
// P' has lambda = 0.  Since none of the moved columns carries objective
// cost, P' has the SAME objective value; since lambda = 0 satisfies the
// pair's product trivially and no other pair's member moves, P' satisfies
// every pair; and because P' is primal feasible + dual feasible + fully
// complementary, it is a genuine KKT point -- strong duality holds at P',
// so every SD-derived downstream certificate (lin_sd row, OE rows, z-free
// SD-template cuts) remains valid at P'.  Fixing lambda's upper bound to 0
// therefore preserves the optimal value and at least one optimal solution.
//
// The map is  lambda -> 0,  z -> z - t*lambda  (t >= 0 chosen below), and
// per absorbed equality row w := (rhs - rest)/a_w.  Feasibility of P' is
// certified row-by-row over the union of lambda's and z's rows:
//
//  1. ABSORBED equality row: the row contains a cost-0, continuous,
//     non-member column singleton w whose forced value (rhs - rest)/a_w is
//     interval-certified inside w's bounds over the hard boxes of ALL other
//     columns (margin: complCertMargin/|a_w|).  The row stays satisfied
//     with unchanged activity for ANY values of the other columns --
//     including the mapped ones -- so it is member-safe.  When w itself is
//     FREE the containment test passes unconditionally (a free singleton
//     absorbs anything -- sound); a free NON-singleton column elsewhere in
//     the row makes the residual interval infinite and the test declines,
//     unless a free w covers it (also sound, same absorber argument).
//  2. TWIN-EXEMPT one-sided inequality: another one-sided row K of lambda's
//     column has, after normalizing both rows to <=-form, identical
//     coefficients on every column except lambda (exact fp equality; the
//     rows come from the same generator) and rhs_K <= rhs_E.  At the mapped
//     point lambda = 0, so act(E) = act(K) + (aE - aK)*0 = act(K) <= rhs_K
//     <= rhs_E: E is satisfied whenever K is.  K itself stays in the
//     direction system (3.), so this cannot chain through an unenforced row.
//  3. DIRECTION one-sided inequality (normalized to <=-form, coefficients
//     a'_lam, a'_z): the per-unit activity change is c0 + c1*t with
//     c0 = -a'_lam, c1 = -a'_z, and the certificate demands c0 + c1*t <= 0,
//     i.e. the row only relaxes along the map.  All such conditions are
//     one-sided linear constraints on t; the release fires iff their
//     intersection with t >= 0 is nonempty.  Rows whose activity changes
//     must not be complementarity member rows (their residual feeds another
//     pair) -- absorbed rows are exempt from that requirement because their
//     activity is invariant.
//
// Numerics: the t-conditions are evaluated in plain floating point; a
// binding condition (c0 + c1*t == 0 at the chosen t) can be off by sub-ulp
// rounding, orders of magnitude below primal_feastol.  This is the same
// class of honest, documented gap as the C2 scratch floor (see
// docs/propagation_hardening.md); everything interval-based (absorbers)
// carries the standard scale-aware margin.
//
// WHY the blanket dual-reduction ban (hasComplementarity()) does not apply:
// the generic dominated-column argument is blind to the pairs; this rule
// requires lambda to be the dual side of EXACTLY ONE pair, moves only
// non-member helper columns, and produces a mapped point that satisfies
// every pair -- the mapping preserves the complementarity-feasible set's
// optimal value by construction.
HPresolve::Result HPresolve::complRedundancyRelease(
    HighsPostsolveStack& postsolve_stack, size_t& numFixed) {
  if (!options->bilevel_presolve_compl_redundancy) return Result::kOk;
  ++complTiming.redundancyCalls;
  const double eps = primal_feastol;
  const double inf = kHighsInf;

  // Work caps: the certificate only pays on small dual columns; anything
  // bigger is skipped rather than half-checked.
  const HighsInt kMaxLamCol = 32;   // lambda / helper column length
  const HighsInt kMaxRowLen = 64;   // absorbed / twin / helper-scan row length
  const int kMaxHelpers = 4;        // helper candidates tried per lambda

  // lambda must be the dual (second) side of exactly one pair and never a
  // primal (first) side.  Dense per-column counts: the hash containers this
  // replaces were rebuilt from scratch on every pass, i.e. O(#pairs) hash
  // inserts per fastPresolveLoop iteration.
  std::vector<HighsInt>& secondCount = complC5SecondCount_;
  std::vector<uint8_t>& firstCols = complC5IsFirst_;
  secondCount.assign(model->num_col_, 0);
  firstCols.assign(model->num_col_, 0);
  // Range-guarded exactly like okSetInput's member-flag loops: these are
  // DENSE arrays indexed by raw pair column indices, so an out-of-range
  // index would be a silent heap write here (the unordered_map/set this
  // replaced merely stored a garbage key).  The codebase does not assume
  // pair indices are in range -- do not assume it here either.
  const HighsInt nCol = model->num_col_;
  auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
  for (const auto& pair : model->bilevel_.pairs) {
    if (validCol(pair.second)) ++secondCount[pair.second];
    if (validCol(pair.first)) firstCols[pair.first] = 1;
  }
  for (const auto& pair : model->bilevel_.row_pairs)
    if (validCol(pair.second)) ++secondCount[pair.second];

  // --- dirty-set bookkeeping (see the memo contract in HPresolve.h) -------
  // Propagate the column channel first, stamped at the pass we are leaving,
  // then open the new pass: a memo taken at pass P is valid at pass P+1
  // exactly while every row of its lambda carries a touch stamp < P.
  if (complC5Hash_.size() != static_cast<size_t>(model->num_col_) ||
      complC5RowTouch_.size() != static_cast<size_t>(model->num_row_)) {
    complC5Hash_.assign(model->num_col_, 0);
    complC5Pass_.assign(model->num_col_, -1);
    complC5ColDirty_.assign(model->num_col_, 0);
    complC5DirtyCols_.clear();
    complC5RowTouch_.assign(model->num_row_, complC5PassCounter_);
  }
  for (const HighsInt c : complC5DirtyCols_) {
    complC5ColDirty_[c] = 0;
    for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos])
      complC5RowTouch_[Arow[pos]] = complC5PassCounter_;
  }
  complC5DirtyCols_.clear();
  ++complC5PassCounter_;

  // Hash of the certificate's level-1 inputs (lambda's own column state, its
  // pair role, and the identity/coefficient/bounds/size/member flag of every
  // row it sits in).  Level-2 inputs are covered by complC5RowTouch_.
  auto hashMix = [](uint64_t h, uint64_t v) {
    return h ^ (v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
  };
  auto hashDbl = [&](uint64_t h, double d) {
    uint64_t u;
    std::memcpy(&u, &d, sizeof(u));
    return hashMix(h, u);
  };
  auto levelOneHash = [&](HighsInt lam) {
    uint64_t h = 0xcbf29ce484222325ULL;
    h = hashDbl(h, model->col_lower_[lam]);
    h = hashDbl(h, model->col_upper_[lam]);
    h = hashDbl(h, model->col_cost_[lam]);
    h = hashMix(h, static_cast<uint64_t>(
                       model->integrality_.empty()
                           ? 0
                           : static_cast<int>(model->integrality_[lam])));
    h = hashMix(h, static_cast<uint64_t>(colsize[lam]));
    h = hashMix(h, static_cast<uint64_t>(secondCount[lam]));
    h = hashMix(h, static_cast<uint64_t>(firstCols[lam]));
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      h = hashMix(h, static_cast<uint64_t>(row));
      h = hashDbl(h, Avalue[pos]);
      h = hashMix(h, static_cast<uint64_t>(rowDeleted[row] ? 1 : 0));
      h = hashDbl(h, model->row_lower_[row]);
      h = hashDbl(h, model->row_upper_[row]);
      h = hashMix(h, static_cast<uint64_t>(rowsize[row]));
      h = hashMix(h, static_cast<uint64_t>(isComplRow(row) ? 1 : 0));
    }
    return h;
  };

  std::unordered_map<HighsInt, double>& rowScaleCache = complRowScaleCache_;

  auto isContinuous = [&](HighsInt col) {
    return model->integrality_.empty() ||
           model->integrality_[col] == HighsVarType::kContinuous;
  };

  // One-sided-inequality normalization to <=-form.  Returns false for
  // equality/ranged rows.  sgn = +1 keeps the row, -1 negates it.
  auto normalizeIneq = [&](HighsInt row, double& sgn, double& rhs) {
    const double rl = model->row_lower_[row];
    const double ru = model->row_upper_[row];
    const bool hasLo = rl != -inf, hasUp = ru != inf;
    if (hasLo == hasUp) return false;  // equality/ranged or free row
    if (hasUp) {
      sgn = 1.0;
      rhs = ru;
    } else {
      sgn = -1.0;
      rhs = -rl;
    }
    return true;
  };

  // Absorber test for an equality row (rl == ru finite): some cost-0
  // continuous non-member column singleton w != lam whose forced value is
  // interval-contained in its bounds (margin complCertMargin/|a_w|).
  auto rowAbsorbable = [&](HighsInt row, HighsInt lam) {
    const double rl = model->row_lower_[row];
    if (rl != model->row_upper_[row] || rl == -inf || rl == inf) return false;
    if (rowsize[row] > kMaxRowLen) return false;
    for (const HighsSliceNonzero& nz : getRowVector(row)) {
      const HighsInt w = nz.index();
      if (w == lam) continue;
      if (colsize[w] != 1) continue;
      if (isComplMember(w)) continue;
      if (model->col_cost_[w] != 0.0) continue;
      if (!isContinuous(w)) continue;
      const double a = nz.value();
      if (a == 0.0) continue;
      const double resLo = impliedRowBounds.getResidualSumLowerOrig(row, w, a);
      const double resHi = impliedRowBounds.getResidualSumUpperOrig(row, w, a);
      double wlo, whi;
      if (a > 0) {
        wlo = resHi >= inf ? -inf : (rl - resHi) / a;
        whi = resLo <= -inf ? inf : (rl - resLo) / a;
      } else {
        wlo = resLo <= -inf ? -inf : (rl - resLo) / a;
        whi = resHi >= inf ? inf : (rl - resHi) / a;
      }
      const double m = complCertMargin(row, rowScaleCache) / std::fabs(a);
      const double wl = model->col_lower_[w], wu = model->col_upper_[w];
      const bool loOk = wl == -inf || (wlo > -inf && wlo >= wl + m);
      const bool hiOk = wu == inf || (whi < inf && whi <= wu - m);
      if (loOk && hiOk) return true;
    }
    return false;
  };

  // Classification of one of lambda's rows, normalized to <=-form.  The
  // scratch vectors live at call scope: they were function-local per lambda
  // and cost four heap allocations per certificate try (millions per pass on
  // pair-dense models).
  struct IneqRow {
    HighsInt row;
    double sgn;    // normalization to <=-form
    double rhs;    // normalized rhs
    double aLam;   // normalized lambda coefficient
    bool exempt;
  };
  std::vector<IneqRow> ineq;
  std::vector<const IneqRow*> kept;
  std::vector<const IneqRow*> blocked;
  std::vector<HighsInt> helpers;

  // The certificate proper: pure (reads only, commits nothing), so its
  // verdict is a function of the inputs the memo tracks.  `memoizable` is
  // cleared as soon as the evaluation reaches the helper arm, which reads
  // rows outside lambda's own neighbourhood.
  auto certify = [&](HighsInt lam, bool& memoizable) -> bool {
    // Classify lambda's rows.
    ineq.clear();
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      if (rowDeleted[row]) continue;
      if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
        continue;  // free row constrains nothing
      double sgn, rhs;
      if (normalizeIneq(row, sgn, rhs)) {
        if (isComplRow(row)) return false;  // residual feeds a pair
        ineq.push_back({row, sgn, rhs, sgn * Avalue[pos], false});
      } else {
        // equality (or ranged, which rowAbsorbable rejects): must absorb
        if (!rowAbsorbable(row, lam)) return false;
      }
    }

    // Twin exemption: process in (rhs asc, aLam desc) order so every kept
    // row precedes the rows it can exempt (kept.rhs <= exempt.rhs) and the
    // kept representative of a twin group carries the weakest t-burden.
    std::sort(ineq.begin(), ineq.end(), [](const IneqRow& a, const IneqRow& b) {
      return a.rhs < b.rhs || (a.rhs == b.rhs && a.aLam > b.aLam);
    });
    auto twinOf = [&](const IneqRow& kept, const IneqRow& cand) {
      // identical normalized coefficients on every column except lam
      if (rowsize[kept.row] != rowsize[cand.row]) return false;
      if (rowsize[cand.row] > kMaxRowLen) return false;
      for (const HighsSliceNonzero& nz : getRowVector(cand.row)) {
        const HighsInt c = nz.index();
        if (c == lam) continue;
        const HighsInt kpos = findNonzero(kept.row, c);
        if (kpos == -1) return false;
        if (kept.sgn * Avalue[kpos] != cand.sgn * nz.value()) return false;
      }
      return true;
    };
    for (size_t i = 0; i < ineq.size(); ++i) {
      if (ineq[i].exempt) continue;
      for (size_t k = 0; k < i; ++k) {
        if (ineq[k].exempt) continue;
        if (ineq[k].rhs <= ineq[i].rhs && twinOf(ineq[k], ineq[i])) {
          ineq[i].exempt = true;
          break;
        }
      }
    }

    // Direction system.  First try without a helper (t irrelevant): every
    // kept row must have c0 = -aLam <= 0.
    kept.clear();
    blocked.clear();
    for (const IneqRow& r : ineq) {
      if (r.exempt) continue;
      kept.push_back(&r);
      if (-r.aLam > 0.0) blocked.push_back(&r);
    }
    bool certified = blocked.empty();

    if (!certified) {
      // Helper candidates: free, cost-0, continuous, non-member columns of
      // the blocked rows whose own rows are all one-sided non-member
      // inequalities.
      helpers.clear();
      for (size_t bi = 0; bi < blocked.size() && bi < 2; ++bi) {
        const HighsInt brow = blocked[bi]->row;
        if (rowsize[brow] > kMaxRowLen) continue;
        for (const HighsSliceNonzero& nz : getRowVector(brow)) {
          const HighsInt h = nz.index();
          if ((int)helpers.size() >= kMaxHelpers) break;
          if (h == lam || isComplMember(h)) continue;
          if (model->col_cost_[h] != 0.0) continue;
          if (!isContinuous(h)) continue;
          if (model->col_lower_[h] != -inf || model->col_upper_[h] != inf)
            continue;
          if (colsize[h] > kMaxLamCol) continue;
          if (std::find(helpers.begin(), helpers.end(), h) != helpers.end())
            continue;
          helpers.push_back(h);
        }
      }

      for (const HighsInt h : helpers) {
        // From here the certificate reads the helper's OWN rows, which are
        // not in lambda's tracked neighbourhood: the verdict must not be
        // memoized.
        memoizable = false;
        // z's own rows must all be one-sided non-member inequalities (an
        // equality containing the free z can never absorb it).
        bool hOk = true;
        for (HighsInt pos = colhead[h]; pos != -1 && hOk; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
            continue;  // free row constrains nothing
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs) || isComplRow(row)) hOk = false;
        }
        if (!hOk) continue;

        double tlo = 0.0, thi = inf;
        bool tInfeasible = false;
        auto addCond = [&](double c0, double c1) {
          // condition: c0 + c1 * t <= 0 over t in [tlo, thi]
          if (c1 == 0.0) {
            if (c0 > 0.0) tInfeasible = true;
          } else if (c1 < 0.0) {
            tlo = std::max(tlo, c0 / -c1);
          } else {
            thi = std::min(thi, -c0 / c1);
          }
        };
        // kept lambda-rows (helper coefficient looked up per row)
        for (const IneqRow* r : kept) {
          const HighsInt hpos = findNonzero(r->row, h);
          const double aH = hpos == -1 ? 0.0 : r->sgn * Avalue[hpos];
          addCond(-r->aLam, -aH);
        }
        // helper-only rows (rows of z that do not contain lam; rows that do
        // are already classified above -- kept or twin-exempt)
        for (HighsInt pos = colhead[h]; pos != -1; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (findNonzero(row, lam) != -1) continue;
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs)) continue;  // unreachable (hOk)
          addCond(0.0, -sgn * Avalue[pos]);
        }
        if (!tInfeasible && tlo <= thi) {
          certified = true;
          break;
        }
      }
    }

    return certified;
  };

  // Attempt to certify the release of `lam`; on success commit lam := 0.
  // Returns kOk always except on a propagation error from changeColUpper.
  auto tryRelease = [&](HighsInt lam, HighsInt pairRow) -> Result {
    ++complTiming.redundancyScans;
    if (colDeleted[lam]) return Result::kOk;
    if (model->col_upper_[lam] <= eps) return Result::kOk;  // already resolved
    if (model->col_lower_[lam] > 0.0 || model->col_lower_[lam] < -eps)
      return Result::kOk;
    if (model->col_cost_[lam] != 0.0) return Result::kOk;
    if (!isContinuous(lam)) return Result::kOk;
    if (secondCount[lam] != 1 || firstCols[lam]) return Result::kOk;
    if (colsize[lam] > kMaxLamCol) return Result::kOk;
    ++complTiming.redundancyTries;

    // Dirty-set skip: a memoized DECLINE stands while none of lambda's rows
    // has been touched since it was taken and its level-1 hash is unchanged.
    const uint64_t hash = levelOneHash(lam);
    if (complC5Pass_[lam] >= 0 && complC5Hash_[lam] == hash) {
      bool clean = true;
      for (HighsInt pos = colhead[lam]; pos != -1 && clean; pos = Anext[pos])
        if (complC5RowTouch_[Arow[pos]] >= complC5Pass_[lam]) clean = false;
      if (clean) {
        ++complTiming.redundancySkips;
        return Result::kOk;
      }
    }

    bool memoizable = true;
    const bool certified = certify(lam, memoizable);
    if (!certified) {
      // certify() commits nothing, so the hash taken above still describes
      // the state the decline was derived from.
      complC5Hash_[lam] = hash;
      complC5Pass_[lam] = memoizable ? complC5PassCounter_ : int64_t{-1};
      return Result::kOk;
    }
    complC5Pass_[lam] = -1;
    if (complFbbtLog())
      fprintf(stderr, "[compl-redundancy] release origCol=%d origRow=%d\n",
              (int)postsolve_stack.getOrigColIndex(lam),
              pairRow >= 0 ? (int)postsolve_stack.getOrigRowIndex(pairRow)
                           : -1);
    HPRESOLVE_CHECKED_CALL(changeColUpper(lam, 0.0));
    // An OPTIMALITY argument (some optimal dual has lambda = 0), not a
    // feasibility one: mark it so the effective-bounds back-map does not
    // publish [0, 0] as a bound of the original model.
    postsolve_stack.markOptimalityFix(lam);
    ++numFixed;
    return Result::kOk;
  };

  for (const auto& pair : model->bilevel_.row_pairs) {
    if (rowDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, pair.first));
  }
  for (const auto& pair : model->bilevel_.pairs) {
    if (colDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, HighsInt{-1}));
  }
  return Result::kOk;
}

bool HPresolve::complSideFixedAtZero(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second) <= eps;
  }
  return model->col_upper_[col] <= eps && model->col_lower_[col] >= -eps;
}

bool HPresolve::complSidePositive(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && it->second > eps;
  }
  return model->col_lower_[col] > eps;
}

bool HPresolve::complPrimalSideResolved(
    const HighsLp::HighsComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value: resolved iff that value sits at the reference
    // bound (residual zero there)
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second - bv) <= eps;
  }
  // live: pinned at the reference bound by its model bounds
  return model->col_upper_[col] <= bv + eps &&
         model->col_lower_[col] >= bv - eps;
}

bool HPresolve::complPrimalSidePositive(
    const HighsLp::HighsComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value strictly away from the reference bound: the
    // residual is committed positive, so the dual partner must be zero
    auto it = complColFixValue.find(col);
    if (it == complColFixValue.end()) return false;
    return pair.at_upper ? it->second < bv - eps : it->second > bv + eps;
  }
  // live: the committed hard bounds keep the column strictly away from the
  // reference bound
  return pair.at_upper ? model->col_upper_[col] < bv - eps
                       : model->col_lower_[col] > bv + eps;
}

HPresolve::Result HPresolve::releaseResolvedComplementarityPairs() {
  // A complementarity pair is resolved once one side is pinned at zero: the
  // product condition then holds for every feasible point, branching on the
  // pair is unnecessary, and -- crucially -- the surviving side no longer
  // needs member protection.  Releasing it re-opens substitution,
  // aggregation, parallel-column detection and implied-bound recording for
  // that column/row, so the generic reductions can cascade (the
  // complementarity analogue of eliminating a redundant SOS1 constraint).
  //
  // Before dropping, commit the forced side of half-decided pairs: a side
  // bounded away from zero by a *committed hard* bound (or removed at a
  // strictly positive fix value) forces the partner to zero.  Soft/implied
  // bounds must not trigger this (see the Phase-2 note above): they are not
  // committed statements about the feasible set.
  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    // s side measured as its residual from the pair's reference bound; the
    // dual side stays a plain value-at-zero test.
    const bool sPos = complPrimalSidePositive(pair);
    const bool lamPos = complSidePositive(lam_col);
    if (sPos && lamPos) return Result::kPrimalInfeasible;
    if (sPos && !colDeleted[lam_col] && !complSideFixedAtZero(lam_col)) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
    } else if (lamPos && !colDeleted[s_col] &&
               !complPrimalSideResolved(pair)) {
      // the primal side must sit AT its reference bound; bounds crossing is
      // caught by checkColBounds inside changeColUpper/Lower
      HPRESOLVE_CHECKED_CALL(pair.at_upper
                                 ? changeColLower(s_col, pair.bound_val)
                                 : changeColUpper(s_col, pair.bound_val));
    }
  }

  // Row pairs: a dual bounded away from zero pins the row active at the
  // pair's reference side (the sound, hard-bound version of the disabled
  // Phase 2) -- the residual is then identically zero and the pair is
  // resolved.
  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    if (rowDeleted[row]) continue;
    if (!complSidePositive(pair.second)) continue;
    // The reference bound is the live bound on the pair's side (see the
    // fixpoint pass); pin the opposite side to it.  Finiteness is validation
    // only -- affine-consistent rewrites preserve it.
    const double bv = pair.at_upper ? model->row_upper_[row]
                                    : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    // Already pinned at THIS pair's side: nothing to do (the per-pair form
    // of the historic isEquation skip; see the fixpoint pass).
    if (pair.at_upper ? model->row_lower_[row] >= bv - primal_feastol
                      : model->row_upper_[row] <= bv + primal_feastol)
      continue;
    if (pair.at_upper)
      model->row_lower_[row] = bv;
    else
      model->row_upper_[row] = bv;
    // equality now: drop the inequality's dual sign claim (see the fixpoint
    // pass -- freeing both sides is always sound)
    changeRowDualLower(row, -kHighsInf);
    changeRowDualUpper(row, kHighsInf);
    markChangedRow(row);
    // a newly created equation must enter the equation set (reinsertEquation
    // only handles rows that are already in it)
    if (eqiters[row] == equations.end())
      eqiters[row] = equations.emplace(rowsize[row], row).first;
  }

  dropResolvedComplementarityPairs();

  return Result::kOk;
}

void HPresolve::dropResolvedComplementarityPairs() {
  bool anyReleased = false;

  auto& pairs = model->bilevel_.pairs;
  for (size_t k = 0; k < pairs.size();) {
    // s side resolved when pinned AT the pair's reference bound (residual
    // zero); dual side when pinned at zero.  The swap-erase copies the whole
    // struct, so at_upper/bound_val ride along.
    if (complPrimalSideResolved(pairs[k]) ||
        complSideFixedAtZero(pairs[k].second)) {
      pairs[k] = pairs.back();
      pairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  auto& rowPairs = model->bilevel_.row_pairs;
  for (size_t k = 0; k < rowPairs.size();) {
    const HighsInt row = rowPairs[k].first;
    const HighsInt lam = rowPairs[k].second;
    // Resolved when the dual is pinned at zero, when the row is pinned to
    // equality AT this pair's reference bound (residual identically zero, so
    // the pair holds for ANY dual value -- with one pair per row side every
    // pin in the current pipeline lands at the pair's own side, so the plain
    // isEquation test is that per-pair test; a ranged row's other-side pin
    // is unreachable until two-pair rows exist, see the struct docs), or
    // when the row was removed -- rowPresolve only allows that once the dual
    // is pinned, so a removal that is neither of the first two is the one
    // case that would actually relax the model.
    //
    // The three reasons are distinguished HERE because this is the only place
    // that can tell them apart: removeRow leaves row_lower_/row_upper_ intact,
    // so isEquation still reads the bounds the row had when it was removed;
    // once presolve has finished that information is unrecoverable.
    // (post-hoc-check false-alarm history: docs/internal/misc.md)
    const bool dual_pinned = complSideFixedAtZero(lam);
    // Residual zero means the row is pinned active AT THIS PAIR'S reference
    // side: its far bound has reached the pair's side bound.  For a
    // one-sided row that is exactly isEquation(row) (the historic test); a
    // ranged row pinned at its OTHER side keeps a positive residual here and
    // must NOT be released.  removeRow leaves the bounds readable, so this
    // still evaluates correctly for a removed row.
    const double bv = rowPairs[k].at_upper ? model->row_upper_[row]
                                           : model->row_lower_[row];
    const bool residual_zero =
        bv > -kHighsInf && bv < kHighsInf &&
        (rowPairs[k].at_upper
             ? model->row_lower_[row] >= bv - primal_feastol
             : model->row_upper_[row] <= bv + primal_feastol);
    const bool removed = rowDeleted[row];
    // For a removed row the verdict was recorded at deletion time (2 = the
    // row was still slack with an unpinned dual); anything else is sound.
    const bool removed_unresolved =
        removed && row < (HighsInt)complRowDeletedResolved.size() &&
        complRowDeletedResolved[row] == 2;
    if (dual_pinned || residual_zero || removed) {
      if (removed_unresolved)
        // kError, not kWarning: this is the one release reason that actually
        // relaxes the model, i.e. the solver may go on to report a wrong
        // optimum as "Optimal".  kWarning is routinely filtered in batch
        // runs, which is exactly where a silent wrong answer does the most
        // damage.  The status is deliberately NOT turned into
        // kPrimalInfeasible: the model is RELAXED, not infeasible, so that
        // verdict would be wrong too -- and MEASURED over the 434 curated
        // instances this branch never fires (841291 row-pair releases, 330
        // of them by row removal, verdict 2 exactly 0 times), so changing
        // control flow here would be a change to a path no measurement can
        // exercise.  The diagnostic is the shippable half.
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity row pair (row %d, dual col %d) released "
                     "because the row was removed while its residual could "
                     "still be positive and its dual is not pinned at zero; "
                     "model may be relaxed\n",
                     (int)row, (int)lam);
      rowPairs[k] = rowPairs.back();
      rowPairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  if (!anyReleased) return;

  // Rebuild the member flags from the surviving pairs and queue every
  // released column/row (and the rows it appears in) for another pass of the
  // generic reductions, which may now act on it.
  complC5InvalidateMemo();
  std::vector<uint8_t> oldColMember = colComplMember;
  std::vector<uint8_t> oldRowMember = rowComplMember;

  std::fill(colComplMember.begin(), colComplMember.end(), uint8_t{0});
  if (!colBoundPairPrimal.empty())
    std::fill(colBoundPairPrimal.begin(), colBoundPairPrimal.end(),
              uint8_t{0});
  std::fill(rowComplMember.begin(), rowComplMember.end(), uint8_t{0});
  std::fill(rowComplDual.begin(), rowComplDual.end(), HighsInt{-1});

  for (const auto& pair : pairs) {
    colComplMember[pair.first] = 1;
    colComplMember[pair.second] = 1;
    if ((pair.at_upper || pair.bound_val != 0.0) &&
        pair.first < (HighsInt)colBoundPairPrimal.size())
      colBoundPairPrimal[pair.first] = 1;
  }
  for (const auto& pair : rowPairs) {
    rowComplMember[pair.first] = 1;
    rowComplDual[pair.first] = pair.second;
    colComplMember[pair.second] = 1;
  }

  for (HighsInt col = 0; col < HighsInt(oldColMember.size()); ++col) {
    if (!oldColMember[col] || colComplMember[col]) continue;
    complColFixValue.erase(col);
    if (colDeleted[col]) continue;
    markChangedCol(col);
    for (const HighsSliceNonzero& nonzero : getColumnVector(col))
      markChangedRow(nonzero.index());
  }
  for (HighsInt row = 0; row < HighsInt(oldRowMember.size()); ++row) {
    if (oldRowMember[row] && !rowComplMember[row] && !rowDeleted[row])
      markChangedRow(row);
  }
}

HPresolve::Result HPresolve::complementarityProbing(HighsInt& numCommits) {
  ComplTimeScope setupScope(complTiming.probeSetupT);
  numCommits = 0;
  const double eps = primal_feastol;
  // Pair-safe guard.  commitIntersection below may pin a complementarity
  // MEMBER at zero.  That RESOLVES the pair: releaseResolvedComplementarityPairs
  // drops it, both members lose colComplMember protection, and the generic
  // reductions then substitute away the KKT rows they live in.  The deduction
  // itself is sound (union of the two probe branches) but resolving pairs
  // this way can be catastrophic for the search; declining a valid tightening
  // is always sound, so the guard is safe by construction.
  //
  // The guard is mechanism-based and round-independent: decline a zero pin
  // on a member whose CURRENT upper bound is already FINITE -- what hurts is
  // not the pin's strength but that ub=0 KILLS the pair (never branched on,
  // never yields a complementarity cut again).  A member still carrying +inf
  // is exempt: pinning it is a genuine strengthening.  Declining always
  // costs weish10 2.4x the nodes (OR30/weish10 measurements and the history
  // of the rejected modes: docs/presolve_paper_analysis.md).
  HighsInt numPairSafeSkips = 0;
  // Resolving-pin levels per member column, for the pair-safe guard below:
  // committing col_upper down to ubPinLevel[c] (dual members and lower-side
  // s members -- level 0 for every historic pair) or col_lower up to
  // lbPinLevel[c] (upper-side s members) RESOLVES a pair, which is exactly
  // what pair-safe mode declines.  The lb direction had no guard before
  // because no pair could be resolved by raising a lower bound.
  // emplace is first-wins: a column serving as the dual of one pair AND the
  // nonzero-bound primal of another would keep only one level.  KKT models
  // cannot produce that (primal and dual index ranges are disjoint), and the
  // guard is a productivity heuristic, not a soundness gate.
  std::unordered_map<HighsInt, double> ubPinLevel;
  std::unordered_map<HighsInt, double> lbPinLevel;
  for (const auto& pr : model->bilevel_.pairs) {
    ubPinLevel.emplace(pr.second, 0.0);
    if (pr.at_upper)
      lbPinLevel.emplace(pr.first, pr.bound_val);
    else
      ubPinLevel.emplace(pr.first, pr.bound_val);
  }
  for (const auto& rp : model->bilevel_.row_pairs)
    ubPinLevel.emplace(rp.second, 0.0);
  setupScope.stop();
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  struct TimeGuard {
    double start;
    ~TimeGuard() {
      if (complTimingEnabled)
        complTiming.probing += complTiming.now() - start;
    }
  } timeGuard{timeStart};

  // Infeasibility margin: a probe declared infeasible commits the opposite
  // side permanently, so require a clear violation (10x feastol, scaled).
  auto violated = [&](double excess, double bound) {
    return excess > 10.0 * eps * (1.0 + std::fabs(bound));
  };

  // Temporary bound overlay, epoch-stamped so consecutive probes reuse the
  // scratch vectors without clearing them.
  std::vector<double> probeLb(model->num_col_);
  std::vector<double> probeUb(model->num_col_);
  std::vector<HighsInt> probeEpoch(model->num_col_, -1);
  std::vector<HighsInt> touched;  // columns with overlay bounds, this probe
  HighsInt epoch = -1;

  auto colLb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeLb[c] : model->col_lower_[c];
  };
  auto colUb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeUb[c] : model->col_upper_[c];
  };

  // Global work budget over the whole pass (nonzeros visited); each probe
  // stops when exhausted -- a truncated probe is still valid, just weaker.
  // The per-probe cap keeps one cascading probe from eating the whole budget
  // so that every pair gets its share; the row-size cap keeps dense rows
  // (whose residual bounds are loose and rarely deduce anything) out of the
  // propagation queue.
  int64_t nzBudget = std::max(int64_t{1000000}, 20 * (int64_t)numNonzeros());
  const int64_t kProbeNzCap = 50000;
  const HighsInt kProbeMaxRowSize = 500;
  int64_t probeBudget = 0;
  // Unproductive-abort: if a quarter of the budget is gone without a single
  // commit, the instance's structure does not support probing -- stop.
  const int64_t nzBudgetStart = nzBudget;
  auto unproductive = [&]() {
    return numCommits == 0 && nzBudgetStart - nzBudget > nzBudgetStart / 4;
  };

  std::vector<HighsInt> queue;
  std::vector<uint8_t> inQueue(model->num_row_, 0);

  // --- pair-rule candidate index -------------------------------------------
  // The pair rules below can only FIRE for a pair whose s or lambda column
  // carries a probe overlay, or that already fires off the COMMITTED bounds
  // (their triggers `sPos`/`lamPos` read nothing else).  Re-scanning the
  // whole pair vector on every propagation sweep of every probe is
  // O(#probes * #sweeps * #pairs) and dominated presolve on pair-dense KKT
  // models (supportcase19_0_100: 36.9s of a 43.2s presolve).  The candidate
  // set below reproduces exactly the same evaluations, in exactly the same
  // ascending-pair-index order within a sweep -- including the original
  // single-pass semantics that a pair whose column is overlaid by an
  // EARLIER pair of the same sweep is only re-examined if its index is
  // still ahead (the heap only accepts indices > the current position).
  // Same idea as HighsDomain::complAdj_ at node level.
  const std::vector<HighsLp::HighsComplementarityPair>& cpairs =
      model->bilevel_.pairs;
  std::vector<HighsInt> pairAdjStart(model->num_col_ + 1, 0);
  std::vector<HighsInt> pairAdj;
  {
    // Range-guarded like okSetInput's member-flag loops: pairAdjStart is a
    // DENSE array indexed by raw pair column indices, so an out-of-range
    // index would be a silent heap write (the probing code this replaced
    // never indexed by column at all).  A pair with an invalid column
    // simply gets no adjacency entry -- it can then only be visited via
    // staticPairs, which is what the pre-change full scan did for it too.
    const HighsInt nCol = model->num_col_;
    auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
    for (const auto& pr : cpairs) {
      if (validCol(pr.first)) ++pairAdjStart[pr.first];
      if (validCol(pr.second)) ++pairAdjStart[pr.second];
    }
    HighsInt sum = 0;
    for (HighsInt c = 0; c <= model->num_col_; ++c) {
      const HighsInt cnt = pairAdjStart[c];
      pairAdjStart[c] = sum;
      sum += cnt;
    }
    pairAdj.resize(sum);
    std::vector<HighsInt> fill(pairAdjStart.begin(), pairAdjStart.end() - 1);
    for (size_t k = 0; k < cpairs.size(); ++k) {
      if (validCol(cpairs[k].first))
        pairAdj[fill[cpairs[k].first]++] = (HighsInt)k;
      if (validCol(cpairs[k].second))
        pairAdj[fill[cpairs[k].second]++] = (HighsInt)k;
    }
  }
  // Pairs that fire off the committed bounds alone (no overlay needed), i.e.
  // the ones a full ascending scan would evaluate even with an empty overlay.
  //
  // Maintained INCREMENTALLY.  The membership test below reads only
  // col_lower_/col_upper_ of the pair's own two columns, and inside this
  // function the only writers of committed column bounds are changeColUpper/
  // changeColLower (neither cascades to another column: they update implied
  // ROW bounds and mark rows changed, nothing else) called from
  // commitIntersection and probePairAndCommit.  So a pair's membership can
  // only change when one of its two columns is committed, and the column ->
  // pairs adjacency above turns the rebuild into work proportional to the
  // committed columns instead of a full pass over every pair.  The full pass
  // was O(#commits x #pairs) and dominated presolve on pair-dense models with
  // an EMPTY static set (neos-787933_50_50: 16,058 rebuilds x 232,848 pairs =
  // 3.74e9 evaluations = 6.0s of a 6.4s probing pass, |staticPairs| == 0
  // throughout).
  //
  // The set is additionally filtered to pairs whose rule can still DO
  // something.  applyPairRules acts only under `sPos && colUb(lam) > eps` or
  // `lamPos && !sResolved`, and the probe overlay is always contained in the
  // committed bounds, so a pair failing both action guards on the committed
  // bounds fails them under every overlay too -- evaluating it is a no-op in
  // every sweep of every probe.  Pairs already resolved by an earlier commit
  // of this very pass are exactly that case, and re-pushing them into every
  // sweep was the other O(#probes x #pairs) leftover (nexp-150-20-8-5_50_50:
  // 149.6M of 149.7M pair-rule calls came from 10,832 static pairs re-pushed
  // across 31,422 sweeps = 6.7s of a 7.0s probing pass).
  // `sPos && lamPos` (a committed-bound infeasibility) is kept unconditionally.
  std::vector<HighsInt> staticPairs;
  std::vector<uint8_t> inStatic(cpairs.size(), 0);
  std::vector<HighsInt> dirtyCols;
  std::vector<uint8_t> dirtyColFlag(model->num_col_, 0);
  bool staticInitialised = false;
  // Record a committed bound change so the next refresh revisits this
  // column's pairs.  Must be called for EVERY changeCol{Upper,Lower} in this
  // function.
  auto markProbeDirty = [&](HighsInt c) {
    if (c < 0 || c >= model->num_col_ || dirtyColFlag[c]) return;
    dirtyColFlag[c] = 1;
    dirtyCols.push_back(c);
  };
  auto staticQualifies = [&](HighsInt k) {
    const auto& pr = cpairs[k];
    const double bv = pr.bound_val;
    const bool sPos = (pr.at_upper ? bv - model->col_upper_[pr.first]
                                   : model->col_lower_[pr.first] - bv) > eps;
    const bool lamPos = model->col_lower_[pr.second] > eps;
    if (!sPos && !lamPos) return false;
    if (sPos && lamPos) return true;  // committed-bound infeasibility
    if (sPos) return model->col_upper_[pr.second] > eps;
    // lamPos: the s side must not already sit at the pair's reference bound
    return !(pr.at_upper ? model->col_lower_[pr.first] >= bv - eps
                         : model->col_upper_[pr.first] <= bv + eps);
  };
  auto refreshStaticPairs = [&]() {
    ComplTimeScope reb(complTiming.probeRebuildT);
    ++complTiming.probeRebuilds;
    if (!staticInitialised) {
      staticInitialised = true;
      complTiming.probeRebuildScans += (int64_t)cpairs.size();
      for (size_t k = 0; k < cpairs.size(); ++k) {
        if (!staticQualifies((HighsInt)k)) continue;
        inStatic[k] = 1;
        staticPairs.push_back((HighsInt)k);
      }
    } else {
      bool dropped = false;
      for (HighsInt c : dirtyCols) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i) {
          const HighsInt k = pairAdj[i];
          ++complTiming.probeRebuildScans;
          const bool q = staticQualifies(k);
          if (q && !inStatic[k]) {
            inStatic[k] = 1;
            staticPairs.push_back(k);
          } else if (!q && inStatic[k]) {
            inStatic[k] = 0;
            dropped = true;
          }
        }
      }
      if (dropped)
        staticPairs.erase(
            std::remove_if(staticPairs.begin(), staticPairs.end(),
                           [&](HighsInt k) { return !inStatic[k]; }),
            staticPairs.end());
    }
    // Clear the flags on BOTH paths: the initial full scan also consumes
    // dirtyCols, and leaving a flag set would make markProbeDirty a permanent
    // no-op for that column, silently freezing its pairs' membership.
    for (HighsInt c : dirtyCols) dirtyColFlag[c] = 0;
    dirtyCols.clear();
    complTiming.probeStaticSize = (int64_t)staticPairs.size();
  };
  // Per-sweep "already evaluated" stamps and the ascending-order work heap.
  std::vector<HighsInt> pairSweepStamp(cpairs.size(), -1);
  HighsInt pairSweep = -1;
  std::vector<HighsInt> pairHeap;  // min-heap over pair indices

  // Propagate one assumption.  seedCol/seedUb impose ub(seedCol) = seedUb;
  // pinnedRow >= 0 additionally pins that row to [pinnedVal, pinnedVal].
  // Returns false if the assumption is provably infeasible.
  // seedLb/seedUb: the assumed overlay interval of seedCol.  Fixing at zero
  // (the historic single sides) is (col_lower, 0); pinning an upper-side
  // pair member AT its reference bound is (bound_val, col_upper) -- a raised
  // LOWER bound, which the old seedUb-only shape could not express.
  auto probe = [&](HighsInt seedCol, double seedLb, double seedUb,
                   HighsInt pinnedRow, double pinnedVal) -> bool {
    ++complTiming.probes;
    // committed bounds only move between probes (commitIntersection and the
    // two single-side commits, each of which marks the columns it moved)
    if (!staticInitialised || !dirtyCols.empty()) refreshStaticPairs();
    ++epoch;
    touched.clear();
    // Reset only the residual inQueue flags: every popped row clears its own
    // flag, so the set rows are exactly those still sitting in `queue` from
    // the previous probe's exit (unpopped tail / pair-rule enqueues).
    // Sweeping the queue (idempotent on already-popped entries) replaces the
    // O(num_row) full fill.
    for (HighsInt r : queue) inQueue[r] = 0;
    queue.clear();
    probeBudget = std::min(nzBudget, kProbeNzCap);

    auto setOverlay = [&](HighsInt c, double lb, double ub) {
      if (probeEpoch[c] != epoch) {
        probeEpoch[c] = epoch;
        touched.push_back(c);
      }
      probeLb[c] = lb;
      probeUb[c] = ub;
    };
    auto enqueueRowsOfCol = [&](HighsInt c) {
      for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos]) {
        const HighsInt row = Arow[pos];
        if (rowDeleted[row] || inQueue[row]) continue;
        if (rowsize[row] > kProbeMaxRowSize) continue;
        inQueue[row] = 1;
        queue.push_back(row);
      }
    };

    if (seedCol >= 0) {
      if (seedLb > seedUb + eps ||
          model->col_lower_[seedCol] > seedUb + eps ||
          model->col_upper_[seedCol] < seedLb - eps)
        return false;
      setOverlay(seedCol, std::max(seedLb, model->col_lower_[seedCol]),
                 std::min(seedUb, model->col_upper_[seedCol]));
      enqueueRowsOfCol(seedCol);
    }
    if (pinnedRow >= 0 && !inQueue[pinnedRow]) {
      inQueue[pinnedRow] = 1;
      queue.push_back(pinnedRow);
    }

    // Propagation: row sweeps interleaved with complementarity-pair rules
    // (a side provably positive under the assumption forces its partner to
    // zero under the assumption) -- the pair rules are where implications
    // between different pairs come from.
    bool pairRulesPending = true;
    while (pairRulesPending && probeBudget > 0) {
      ++complTiming.probeSweeps;
      ComplTimeScope rowScope(complTiming.probeRowT);
      for (size_t qi = 0; qi < queue.size() && probeBudget > 0; ++qi) {
        const HighsInt row = queue[qi];
        ++complTiming.probeRowPops;
        inQueue[row] = 0;
        const double rl =
            row == pinnedRow ? pinnedVal : model->row_lower_[row];
        const double ru =
            row == pinnedRow ? pinnedVal : model->row_upper_[row];
        if (rl == -kHighsInf && ru == kHighsInf) continue;

        nzBudget -= rowsize[row];
        probeBudget -= rowsize[row];

        // activity bounds under the overlay, with infinity counting
        HighsCDouble minAct = 0.0, maxAct = 0.0;
        HighsInt numInfMin = 0, numInfMax = 0;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const double l = colLb(nz.index());
          const double u = colUb(nz.index());
          const double a = nz.value();
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;
          if (cmin == -kHighsInf)
            ++numInfMin;
          else
            minAct += cmin;
          if (cmax == kHighsInf)
            ++numInfMax;
          else
            maxAct += cmax;
        }

        if (numInfMin == 0 && ru != kHighsInf &&
            violated(double(minAct) - ru, ru))
          return false;
        if (numInfMax == 0 && rl != -kHighsInf &&
            violated(rl - double(maxAct), rl))
          return false;

        // column deductions from the row residuals
        if (numInfMin > 1 && numInfMax > 1) continue;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const HighsInt c = nz.index();
          const double a = nz.value();
          const double l = colLb(c);
          const double u = colUb(c);
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;

          // residual min/max activity of the row without column c
          double resMin, resMax;
          if (numInfMin == 0)
            resMin = double(minAct - cmin);
          else if (numInfMin == 1 && cmin == -kHighsInf)
            resMin = double(minAct);
          else
            resMin = -kHighsInf;
          if (numInfMax == 0)
            resMax = double(maxAct - cmax);
          else if (numInfMax == 1 && cmax == kHighsInf)
            resMax = double(maxAct);
          else
            resMax = kHighsInf;

          double newLb = -kHighsInf, newUb = kHighsInf;
          if (a > 0) {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newUb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newLb = (rl - resMax) / a;
          } else {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newLb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newUb = (rl - resMax) / a;
          }

          // require a meaningful improvement before iterating (a strict
          // threshold: sub-percent tightenings cascade through dense blocks
          // at real cost and buy nothing downstream)
          bool improved = false;
          double lb2 = l, ub2 = u;
          if (newUb < ub2 - std::max(1000.0 * eps, 1e-2 * std::fabs(ub2)) ||
              (ub2 == kHighsInf && newUb != kHighsInf)) {
            ub2 = newUb;
            improved = true;
          }
          if (newLb > lb2 + std::max(1000.0 * eps, 1e-2 * std::fabs(lb2)) ||
              (lb2 == -kHighsInf && newLb != -kHighsInf)) {
            lb2 = newLb;
            improved = true;
          }
          if (!improved) continue;
          if (violated(lb2 - ub2, ub2)) return false;
          setOverlay(c, lb2, ub2);
          enqueueRowsOfCol(c);
        }
      }
      // Reset the residual inQueue flags (the unpopped tail left on budget
      // exhaustion; popped rows already cleared their own flag) instead of
      // the O(num_row) full fill.
      for (HighsInt r : queue) inQueue[r] = 0;
      queue.clear();

      // complementarity-pair rules under the overlay.  The s side is
      // measured as its residual from the pair's reference bound (see
      // HighsComplementarityPair); for the historic lower-side bv == 0
      // pairs both directions reduce to the old symmetric value rule.
      rowScope.stop();
      ComplTimeScope pairScope(complTiming.probePairT);
      pairRulesPending = false;
      auto applyPairRules = [&](const HighsLp::HighsComplementarityPair& pr) {
        ++complTiming.probePairRuleCalls;
        const HighsInt s = pr.first, lam = pr.second;
        if (colDeleted[s] || colDeleted[lam]) return true;
        const double bv = pr.bound_val;
        // residual lower bound under the overlay
        const bool sPos =
            (pr.at_upper ? bv - colUb(s) : colLb(s) - bv) > eps;
        const bool lamPos = colLb(lam) > eps;
        if (sPos && lamPos) return false;  // both positive: infeasible
        // residual provably positive -> lam = 0 under the assumption
        if (sPos && colUb(lam) > eps) {
          setOverlay(lam, colLb(lam), 0.0);
          enqueueRowsOfCol(lam);
          pairRulesPending = true;
        }
        // lam provably positive -> s pinned AT its reference bound
        const bool sResolved = pr.at_upper ? colLb(s) >= bv - eps
                                           : colUb(s) <= bv + eps;
        if (lamPos && !sResolved) {
          if (pr.at_upper)
            setOverlay(s, bv, colUb(s));
          else
            setOverlay(s, colLb(s), bv);
          enqueueRowsOfCol(s);
          pairRulesPending = true;
        }
        return true;
      };
      // Candidate-restricted ascending pass (see the pair-rule candidate
      // index above): seed the heap with the committed-bound firing set and
      // the pairs of every column overlaid so far, then feed it the pairs of
      // columns this sweep newly overlays -- but only those still AHEAD of
      // the cursor, which is exactly what the full ascending scan would have
      // reached.
      ++pairSweep;
      pairHeap.clear();
      auto pushPair = [&](HighsInt p) {
        if (pairSweepStamp[p] == pairSweep) return;
        pairSweepStamp[p] = pairSweep;
        pairHeap.push_back(p);
        std::push_heap(pairHeap.begin(), pairHeap.end(),
                       std::greater<HighsInt>());
      };
      auto pushColPairs = [&](HighsInt c, HighsInt after) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i)
          if (pairAdj[i] > after) pushPair(pairAdj[i]);
      };
      complTiming.probeStaticPushes += (int64_t)staticPairs.size();
      for (HighsInt p : staticPairs) pushPair(p);
      size_t touchedSeen = touched.size();
      for (size_t ti = 0; ti < touchedSeen; ++ti)
        pushColPairs(touched[ti], HighsInt{-1});
      while (!pairHeap.empty()) {
        std::pop_heap(pairHeap.begin(), pairHeap.end(),
                      std::greater<HighsInt>());
        const HighsInt p = pairHeap.back();
        pairHeap.pop_back();
        if (!applyPairRules(cpairs[p])) return false;
        // columns newly overlaid by this pair enter the same sweep, but only
        // with their pairs that the ascending scan has not passed yet
        for (; touchedSeen < touched.size(); ++touchedSeen)
          pushColPairs(touched[touchedSeen], p);
      }
      // row pairs: only the "row cannot bind -> dual zero" direction is
      // cheap to evaluate here; skip it (the main fixpoint pass covers it).
    }
    return true;
  };

  // Save the overlay of a finished probe so it can be intersected with the
  // other side's probe.
  std::vector<std::pair<HighsInt, std::pair<double, double>>> sideBounds;
  auto snapshotOverlay = [&]() {
    sideBounds.clear();
    sideBounds.reserve(touched.size());
    for (HighsInt c : touched)
      sideBounds.push_back({c, {probeLb[c], probeUb[c]}});
  };

  // Commit every bound that holds under both assumptions: the union of the
  // two branch feasible sets contains all complementarity-feasible points.
  auto commitIntersection = [&]() -> Result {
    for (const auto& side_entry : sideBounds) {
      const HighsInt c = side_entry.first;
      const auto& bA = side_entry.second;
      if (probeEpoch[c] != epoch) continue;  // not tightened on side B
      if (colDeleted[c]) continue;
      const double newUb = std::max(bA.second, probeUb[c]);
      const double newLb = std::min(bA.first, probeLb[c]);
      const double oldUb = model->col_upper_[c];
      const double oldLb = model->col_lower_[c];
      if (newUb < oldUb - std::max(1000.0 * eps, 1e-3 * std::fabs(oldUb)) ||
          (oldUb == kHighsInf && newUb != kHighsInf)) {
        // Pair-safe guard: skip a bound that would resolve a pair by pinning
        // a member at its resolving level -- 0 for duals and lower-side
        // members with bound_val 0, the reference bound in general (see the
        // note at the top of this function).
        auto pin = ubPinLevel.find(c);
        if (oldUb != kHighsInf &&
            pin != ubPinLevel.end() && newUb <= pin->second + eps &&
            model->col_lower_[c] >= pin->second - eps) {
          ++numPairSafeSkips;
          continue;  // historic flow: a declined pin skips the whole column
        }
        HPRESOLVE_CHECKED_CALL(changeColUpper(c, newUb));
        markProbeDirty(c);
        ++numCommits;
      }
      if (newLb > oldLb + std::max(1000.0 * eps, 1e-3 * std::fabs(oldLb)) ||
          (oldLb == -kHighsInf && newLb != -kHighsInf)) {
        // Mirror guard for the lb direction: raising an upper-side member's
        // lower bound onto its reference bound resolves that pair the same
        // way (unreachable before bound-aware pairs existed).
        auto pin = lbPinLevel.find(c);
        if (oldLb != -kHighsInf &&
            pin != lbPinLevel.end() && newLb >= pin->second - eps &&
            model->col_upper_[c] <= pin->second + eps) {
          ++numPairSafeSkips;
          continue;
        }
        HPRESOLVE_CHECKED_CALL(changeColLower(c, newLb));
        markProbeDirty(c);
        ++numCommits;
      }
    }
    return Result::kOk;
  };

  // Productivity budget: track a fruitless streak (probed pairs since the
  // last commit) and stop once it exceeds a generous cap.  Truncating probing
  // is always sound -- it only forgoes optional tightenings -- and productive
  // instances reset the streak on every commit, so they are never truncated.
  // (rationale + measurements: docs/internal/misc.md)
  constexpr int64_t kMaxFruitlessPairs = 2000;

  // Shared two-sided probe skeleton of the column-pair and row-pair loops
  // below.  Side A (dual = 0) and the side-B-infeasible commit are identical
  // for both pair kinds; the side-B assumption (probeSideB) and the
  // side-A-infeasible commit (commitSideA) are supplied by the caller.
  auto probePairAndCommit =
      [&](HighsInt lam_col, const std::function<bool()>& probeSideB,
          const std::function<Result()>& commitSideA) -> Result {
    // side A: dual = 0
    const bool feasA =
        probe(lam_col, model->col_lower_[lam_col], 0.0, -1, 0.0);
    if (feasA) snapshotOverlay();
    // side B: the pair's own reference-side assumption
    const bool feasB = probeSideB();

    if (!feasA && !feasB) return Result::kPrimalInfeasible;
    if (!feasA) {
      HPRESOLVE_CHECKED_CALL(commitSideA());
      ++numCommits;
    } else if (!feasB) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
      markProbeDirty(lam_col);
      ++numCommits;
    } else {
      HPRESOLVE_CHECKED_CALL(commitIntersection());
    }
    return Result::kOk;
  };

  // ---- column pairs ----
  int64_t fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& cpair = model->bilevel_.pairs[k];
    const HighsInt s_col = cpair.first;
    const HighsInt lam_col = cpair.second;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    if (complPrimalSideResolved(cpair) || complSideFixedAtZero(lam_col))
      continue;
    const HighsInt commitsBefore = numCommits;
    // The s-side assumption pins the column AT the pair's reference bound:
    // (bv, col_upper) for an upper-side pair, (col_lower, bv) otherwise --
    // the historic (col_lower, 0) for bound_val == 0.
    const double bv = cpair.bound_val;
    const double sPinLb = cpair.at_upper ? bv : model->col_lower_[s_col];
    const double sPinUb = cpair.at_upper ? model->col_upper_[s_col] : bv;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: s side pinned at its reference bound
        [&]() { return probe(s_col, sPinLb, sPinUb, -1, 0.0); },
        // side A infeasible: the s side must sit at its reference bound
        [&]() {
          markProbeDirty(s_col);
          return cpair.at_upper ? changeColLower(s_col, bv)
                                : changeColUpper(s_col, bv);
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  // ---- row pairs ----
  fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.row_pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& rpair = model->bilevel_.row_pairs[k];
    const HighsInt row = rpair.first;
    const HighsInt lam_col = rpair.second;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (complSideFixedAtZero(lam_col)) continue;
    const HighsInt commitsBefore = numCommits;

    // The active side to probe is the pair's own reference side; its bound
    // is read live (see the fixpoint pass).  Finiteness is validation only.
    const double pinnedVal = rpair.at_upper ? model->row_upper_[row]
                                            : model->row_lower_[row];
    if (pinnedVal <= -kHighsInf || pinnedVal >= kHighsInf) continue;
    // Already pinned at this pair's side: resolved, nothing to probe (the
    // per-pair form of the historic isEquation skip).
    if (rpair.at_upper ? model->row_lower_[row] >= pinnedVal - eps
                       : model->row_upper_[row] <= pinnedVal + eps)
      continue;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: row active
        [&]() { return probe(-1, 0.0, 0.0, row, pinnedVal); },
        // side A infeasible: the dual cannot vanish, so the row must bind at
        // the pair's side
        [&]() {
          pinRowActive(row, pinnedVal, rpair.at_upper);
          return Result::kOk;
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  if (numPairSafeSkips)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Complementarity probing declined %d pair-resolving "
                "fixings (pair-safe)\n", (int)numPairSafeSkips);
  return Result::kOk;
}

HPresolve::Result HPresolve::presolve(HighsPostsolveStack& postsolve_stack) {
  struct PresolveTimeGuard {
    double start;
    PresolveTimeGuard() : start(complTimingEnabled ? complTiming.now() : 0.0) {}
    ~PresolveTimeGuard() {
      if (!complTimingEnabled) return;
      complTiming.presolve += complTiming.now() - start;
      complTiming.report();
    }
  } presolveTimeGuard;

  // for the inner most loop we take the order roughly from the old presolve
  // but we nest the rounds with a new outer loop which layers the newer
  // presolvers
  //    fast presolve loop
  //        - empty, forcing and dominated rows and row singletons immediately
  //        after each forcing row
  //        - doubleton equations and row singletons immediately after each
  //        successful substitution
  //        - col singletons (can this introduce row singletons? If yes then
  //        immediately remove)
  //        - empty, dominated and weakly dominated columns
  //        - row singletons
  //        - if( !has enough changes ) stop
  // main loop
  //    - fast presolve loop
  //    - parallel rows and columns
  //    - if (changes found) fast presolve loop
  //    - aggregator // add limit that catches many substitutions but stops when
  //    many failures, do not run exhaustively as now
  //    - if (changes found) start main loop from beginning
  //    - primal and dual matrix sparsification
  //    - if (changes found) fast presolve loop
  //    - stop
  //

  auto presolveReturn = [&]() {
    if (mipsolver != nullptr) {
      ComplTimeScope s(complTiming.scaleMipT);
      BEERS_PHASE_SCOPE(kPhScaleMip);
      HPRESOLVE_CHECKED_CALL(scaleMIP(postsolve_stack));
    }

    // Re-sync every surviving row pair's bound_val to the live bound on its
    // (flip-maintained) at_upper side, restoring the at-rest invariant of
    // HighsComplementarityRowPair: presolve rewrites member-row bounds
    // (substitution shifts, fixed-column removal, scaleMIP scaling -- the
    // last of which runs just above), so the registration snapshot is stale
    // by now.  Deleted rows keep readable bounds (removeRow leaves them
    // intact), so syncing them too is harmless; the MIP-side remap rebuilds
    // its pair list from the original model regardless -- this sync serves
    // the standalone presolve API (Highs::presolve / getPresolvedLp).
    for (auto& rpair : model->bilevel_.row_pairs) {
      if (rpair.first < 0 || rpair.first >= model->num_row_) continue;
      rpair.bound_val = rpair.at_upper ? model->row_upper_[rpair.first]
                                       : model->row_lower_[rpair.first];
    }

    // analysePresolveRuleLog() should return true - no errors
    assert(analysis_.analysePresolveRuleLog());
    // Possibly report presolve log
    analysis_.analysePresolveRuleLog(true);
    return Result::kOk;
  };

  // convert model to minimization problem
  if (model->sense_ == ObjSense::kMaximize) {
    for (HighsInt i = 0; i != model->num_col_; ++i)
      model->col_cost_[i] = -model->col_cost_[i];

    model->offset_ = -model->offset_;
    assert(std::isfinite(model->offset_));
    model->sense_ = ObjSense::kMinimize;
  }

  const bool silent = silentLog();
  if (options->presolve != kHighsOffString) {
    // A bilevel run reports presolve as one row of the KKT model block (the
    // final size and the wall time, printed by HighsMipSolver::run), so
    // neither this heading nor the per-round progress lines below belong in
    // the default view -- the heading names a phase the block already names,
    // and "202 rows, 401 cols, 698 nonzeros 0s" is an unlabelled repetition
    // of that row.  Both come back under -V.  A vanilla MIP is untouched.
    if (!silent && (!model->bilevel_.from_bilevel_driver() ||
                    beers::util::beers_verbose()))
      highsLogUser(options->log_options, HighsLogType::kInfo,
                   model->bilevel_.from_bilevel_driver()
                       ? "Presolving KKT model\n"
                       : "Presolving model\n");
  }

  // Perform integer rounding of bounds on integer variables and check
  // for trivial bound violations - which yield
  // Result::kPrimalInfeasible
  HPRESOLVE_CHECKED_CALL(checkOriginalModelBounds());

  // Set up the logic to allow presolve rules, and logging for their
  // effectiveness
  analysis_.setup(this->model, this->options, this->numDeletedRows,
                  this->numDeletedCols, silent);

  if (options->presolve != kHighsOffString) {
    if (mipsolver) mipsolver->mipdata_->cliquetable.setPresolveFlag(true);

    auto report = [&]() {
      if (!silent && (!model->bilevel_.from_bilevel_driver() ||
                      beers::util::beers_verbose())) {
        HighsInt numCol = model->num_col_ - numDeletedCols;
        HighsInt numRow = model->num_row_ - numDeletedRows;
        HighsInt numNonz =
            static_cast<HighsInt>(Avalue.size() - freeslots.size());
        // Only read the run time if it's to be printed
        const double run_time = options->output_flag ? this->timer->read() : 0;
        std::string time_str = highsTimeSecondToString(run_time);
        if (options->timeless_log) time_str = "";
        highsLogUser(options->log_options, HighsLogType::kInfo,
                     "%" HIGHSINT_FORMAT " rows, %" HIGHSINT_FORMAT
                     " cols, %" HIGHSINT_FORMAT " nonzeros %s\n",
                     numRow, numCol, numNonz, time_str.c_str());
      }
    };

    // Need to check for time-out in checkLimits, so make sure that
    // the timer is well defined, and that its total time clock is
    // running
    assert(this->timer);
    assert(this->timer->running());

    if (options->presolve_rule_test) {
      HPRESOLVE_CHECKED_CALL(presolveRuleTest(postsolve_stack));
      return presolveReturn();
    }
    // Read-only complementarity infeasibility prescan: proves the model
    // infeasible from one-hop certificates alone, before the expensive
    // initial row/column scan.  Commits nothing, so a model it cannot
    // decide leaves the run bit-identical (see complInfeasiblePrescan).
    // The follower's free duals get their finite scratch upper bounds
    // first, so the prescan below can already read them: on a follower
    // whose stationarity system is infeasible on its own, that is what
    // proves Infeasible before the initial sweep (complFreeDualUbPass).
    HPRESOLVE_CHECKED_CALL(complFreeDualUbPass(postsolve_stack));
    {
      ComplTimeScope s(complTiming.prescanT);
      HPRESOLVE_CHECKED_CALL(complInfeasiblePrescan());
    }
    {
      ComplTimeScope s(complTiming.initialRCT);
      HPRESOLVE_CHECKED_CALL(initialRowAndColPresolve(postsolve_stack));
    }

    HighsInt numParallelRowColCalls = 0;
    // ReductionType::kEqualityRowAddition(s) has no basis postsolve,
    // so can only be used when basis postsolve is not required - when
    // the problem is a MIP, IPM is run without crossover, or when
    // PDLP is used. However, if the LP is reduced to empty, the basis
    // must not be formed in the case of IPM without crossover or PDLP
    //
    // HighsOptions::lp_presolve_requires_basis_postsolve is true by
    // default, and only switched to false if the solver is IPM
    // without crossover or PDLP
#if ENABLE_SPARSIFY_FOR_LP
    bool trySparsify = true;  // mipsolver != nullptr;
#else
    bool trySparsify =
        mipsolver != nullptr || !options->lp_presolve_requires_basis_postsolve;
#endif
    // Probing only ever fixes/implies through integer (binary) columns via the
    // implication/clique machinery. A bilevel KKT model is routed through the
    // MIP solver for complementarity branching (so mipsolver != nullptr and
    // isMip() is true from the complementarity pairs alone), but is otherwise
    // fully continuous -- probing then scans every round and finds nothing.
    // Gate it on the presence of a genuine integer column.
    bool modelHasIntegerCol = false;
    if (!model->integrality_.empty())
      for (HighsInt iCol = 0; iCol < model->num_col_; ++iCol)
        if (model->integrality_[iCol] != HighsVarType::kContinuous) {
          modelHasIntegerCol = true;
          break;
        }
    bool tryProbing = mipsolver != nullptr && modelHasIntegerCol;
    // bilevel_presolve_compl_probing=off skips complementarityProbing.
    bool tryComplProbing = options->bilevel_presolve_compl_probing;
    HighsInt numCliquesBeforeProbing = -1;
    bool domcolAfterProbingCalled = false;
    bool dependentEquationsCalled = mipsolver != nullptr;
    HighsInt lastPrintSize = kHighsIInf;

    // Start of main presolve loop
    //
    ComplTimeScope mainLoopScope(complTiming.mainLoopT);
    while (true) {
      HighsInt currSize =
          model->num_col_ - numDeletedCols + model->num_row_ - numDeletedRows;
      if (currSize < 0.85 * lastPrintSize) {
        lastPrintSize = currSize;
        report();
      }

      HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      storeCurrentProblemSize();

      // when presolving after a restart the clique table and implication
      // structure may contain substitutions which we apply directly before
      // running the aggregator as they might lose validity otherwise
      if (mipsolver != nullptr) {
        HighsInt numDelCol = 0;
        {
          ComplTimeScope s(complTiming.conflictSubT);
          HPRESOLVE_CHECKED_CALL(
              applyConflictGraphSubstitutions(postsolve_stack, numDelCol));
        }
      }

      if (analysis_.allow_rule_[kPresolveRuleAggregator]) {
        BEERS_PHASE_SCOPE(kPhAggregator);
        HPRESOLVE_CHECKED_CALL(aggregator(postsolve_stack));
      }

      if (problemSizeReduction() > 0.05) continue;

      if (trySparsify && analysis_.allow_rule_[kPresolveRuleSparsify]) {
        HighsInt numNz = numNonzeros();
        {
          BEERS_PHASE_SCOPE(kPhSparsify);
          HPRESOLVE_CHECKED_CALL(sparsify(postsolve_stack));
        }
        double nzReduction =
            100.0 * (1.0 - (numNonzeros() / static_cast<double>(numNz)));

        if (nzReduction > 0) {
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Sparsify removed %.1f%% of nonzeros\n", nzReduction);

          // #1710 exposes that this should not be
          //
          // fastPresolveLoop(postsolve_stack);
          //
          // but
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        }
        trySparsify = false;
      }

      if (analysis_.allow_rule_[kPresolveRuleParallelRowsAndCols] &&
          numParallelRowColCalls < 5) {
        if (shrinkProblemEnabled && (numDeletedCols >= model->num_col_ / 2 ||
                                     numDeletedRows >= model->num_row_ / 2)) {
          ComplTimeScope s(complTiming.shrinkT);
          BEERS_PHASE_SCOPE(kPhShrink);
          HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));

          toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                model->a_matrix_.start_);
          okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                    model->a_matrix_.start_);
        }
        storeCurrentProblemSize();
        {
          BEERS_PHASE_SCOPE(kPhParallelRC);
          HPRESOLVE_CHECKED_CALL(detectParallelRowsAndCols(postsolve_stack));
        }
        ++numParallelRowColCalls;
        if (problemSizeReduction() > 0.05) continue;
      }

      HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      if (mipsolver != nullptr) {
        HighsInt num_strengthened = -1;
        HPRESOLVE_CHECKED_CALL(
            strengthenInequalities(postsolve_stack, num_strengthened));
        assert(num_strengthened >= 0);
        if (num_strengthened > 0)
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Strengthened %" HIGHSINT_FORMAT " coefficients\n",
                      num_strengthened);
      }

      HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      if (mipsolver != nullptr && numCliquesBeforeProbing == -1) {
        numCliquesBeforeProbing = mipsolver->mipdata_->cliquetable.numCliques();
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.domColT);
          HPRESOLVE_CHECKED_CALL(dominatedColumns(postsolve_stack));
        }
        if (problemSizeReduction() > 0.0)
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        if (problemSizeReduction() > 0.05) continue;
      }

      // enumerate solutions.  Same gate as probing above: enumeration only
      // looks at PURE BINARY rows, so on a KKT model that is a MIP solely
      // because of its complementarity pairs it can never fire -- but it
      // still pays prepareProbing's shrinkProblem + full toCSC/okFromCSC
      // round trip every round (measured 1.0-1.3s per call on four curated
      // instances with a 9.46M-nonzero matrix, finding nothing).
      if (mipsolver != nullptr && modelHasIntegerCol &&
          analysis_.allow_rule_[kPresolveRuleEnumeration]) {
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.enumT);
          HPRESOLVE_CHECKED_CALL(enumerateSolutions(postsolve_stack));
        }
        if (problemSizeReduction() > 0.05) continue;
      }

      if (tryProbing && analysis_.allow_rule_[kPresolveRuleProbing]) {
        {
          ComplTimeScope s(complTiming.implIntT);
          HPRESOLVE_CHECKED_CALL(detectImpliedIntegers());
        }
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.genProbingT);
          HPRESOLVE_CHECKED_CALL(runProbing(postsolve_stack));
        }
        tryProbing = probingContingent > numProbed &&
                     (problemSizeReduction() > 1.0 || probingEarlyAbort);
        trySparsify = true;
        if (problemSizeReduction() > 0.05 || tryProbing) continue;
        HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
      }

      // Probing on the complementarity disjunctions.  Runs once, late in the
      // main loop so it benefits from all committed tightenings; any commit
      // re-enters the loop (complementarityBoundTighten then releases the
      // pairs the probing resolved).
      if (tryComplProbing && hasComplementarity()) {
        tryComplProbing = false;
        storeCurrentProblemSize();
        HighsInt numComplCommits = 0;
        {
          BEERS_PHASE_SCOPE(kPhComplProbe);
          HPRESOLVE_CHECKED_CALL(complementarityProbing(numComplCommits));
        }
        if (std::getenv("BEERS_PROBING_TRACE"))
          fprintf(stderr, "[compl-probing] commits: %d\n",
                  (int)numComplCommits);
        if (numComplCommits > 0) {
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Complementarity probing committed %d bounds/fixings\n",
                      (int)numComplCommits);
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
          if (problemSizeReduction() > 0.05) continue;
        }
      }

      if (!dependentEquationsCalled) {
        if (shrinkProblemEnabled && (numDeletedCols >= model->num_col_ / 2 ||
                                     numDeletedRows >= model->num_row_ / 2)) {
          ComplTimeScope s(complTiming.shrinkT);
          BEERS_PHASE_SCOPE(kPhShrink);
          HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));

          toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                model->a_matrix_.start_);
          okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                    model->a_matrix_.start_);
        }
        storeCurrentProblemSize();
        if (analysis_.allow_rule_[kPresolveRuleDependentEquations]) {
          {
            ComplTimeScope s(complTiming.depEqT);
            BEERS_PHASE_SCOPE(kPhDepEq);
            HPRESOLVE_CHECKED_CALL(removeDependentEquations(postsolve_stack));
          }
          dependentEquationsCalled = true;
        }
        // removeDependentFreeCols is a dual reduction (free columns via dual
        // reasoning); unsound under complementarity. See hasComplementarity().
        if (analysis_.allow_rule_[kPresolveRuleDependentFreeCols] &&
            !dualReductionsBanned())
        {
          ComplTimeScope s(complTiming.depFreeColT);
          HPRESOLVE_CHECKED_CALL(removeDependentFreeCols(postsolve_stack));
        }
        if (problemSizeReduction() > 0.05) continue;
      }

      if (mipsolver != nullptr &&
          mipsolver->mipdata_->cliquetable.numCliques() >
              numCliquesBeforeProbing &&
          !domcolAfterProbingCalled) {
        domcolAfterProbingCalled = true;
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.domColT);
          HPRESOLVE_CHECKED_CALL(dominatedColumns(postsolve_stack));
        }
        if (problemSizeReduction() > 0.0)
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        if (problemSizeReduction() > 0.05) continue;
      }

      break;
    }
    mainLoopScope.stop();

    // Now consider removing slacks
    if (options->presolve_remove_slacks)
    {
      ComplTimeScope s(complTiming.slacksT);
      HPRESOLVE_CHECKED_CALL(removeSlacks(postsolve_stack));
    }

    report();
  } else {
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 "\nPresolve is switched off\n");
  }

  return presolveReturn();
}

HPresolve::Result HPresolve::removeSlacks(
    HighsPostsolveStack& postsolve_stack) {
  // SingletonColumns data structure appears not to be retained
  // throughout presolve
  for (HighsInt iCol = 0; iCol != model->num_col_; ++iCol) {
    if (colDeleted[iCol]) continue;
    if (colsize[iCol] != 1) continue;
    if (model->integrality_[iCol] == HighsVarType::kInteger) continue;
    // A complementarity pair member must survive presolve; this path would
    // delete it via markColDeleted without recording complColFixValue, so
    // the pair would be dropped unverified.  Complementarity rows must keep
    // their slack function and must not absorb a substitution either.
    if (isComplMember(iCol)) continue;
    HighsInt coliter = colhead[iCol];
    HighsInt iRow = Arow[coliter];
    assert(Acol[coliter] == iCol);
    assert(!rowDeleted[iRow]);
    if (!isEquation(iRow)) continue;
    if (isComplRow(iRow)) continue;
    double lower = model->col_lower_[iCol];
    double upper = model->col_upper_[iCol];
    double cost = model->col_cost_[iCol];
    double rhs = model->row_lower_[iRow];
    double coeff = Avalue[coliter];
    assert(coeff);
    // Slack is s = (rhs - a^Tx)/coeff
    //
    // Constraint bounds become:
    //
    // For coeff > 0 [rhs - coeff * upper, rhs - coeff * lower]
    //
    // For coeff < 0 [rhs - coeff * lower, rhs - coeff * upper]
    model->row_lower_[iRow] =
        coeff > 0 ? rhs - coeff * upper : rhs - coeff * lower;
    model->row_upper_[iRow] =
        coeff > 0 ? rhs - coeff * lower : rhs - coeff * upper;
    if (cost) {
      // Cost is (cost * rhs / coeff) + (col_cost - (cost/coeff) row_values)^Tx
      double multiplier = cost / coeff;
      for (const HighsSliceNonzero& nonzero : getRowVector(iRow)) {
        HighsInt local_iCol = nonzero.index();
        double local_value = nonzero.value();
        model->col_cost_[local_iCol] -= multiplier * local_value;
      }
      model->offset_ += multiplier * rhs;
    }
    //
    postsolve_stack.slackColSubstitution(iRow, iCol, rhs, getRowVector(iRow));

    markColDeleted(iCol);

    unlink(coliter);
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::checkTimeLimit() {
  assert(timer);
  if (options->time_limit < kHighsInf && timer->read() >= options->time_limit) {
    time_limit_stopped_ = true;
    return Result::kStopped;
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::checkLoopTimeLimit(size_t iteration,
                                                size_t interval,
                                                const char* loop) {
  assert(interval > 0 && (interval & (interval - 1)) == 0);
  if ((iteration & (interval - 1)) != 0) return Result::kOk;
  if (checkTimeLimit() == Result::kOk) return Result::kOk;
  highsLogDev(options->log_options, HighsLogType::kInfo,
              "Presolve stopped at the time limit in %s\n", loop);
  return Result::kStopped;
}

HPresolve::Result HPresolve::checkLimits(HighsPostsolveStack& postsolve_stack) {
  size_t numreductions = postsolve_stack.numReductions();

  bool debug_report = false;
  HighsInt check_col = debugGetCheckCol();
  HighsInt check_row = debugGetCheckRow();
  bool col_bound_change = false;
  bool row_bound_change = false;
  if (check_col >= 0 || check_row >= 0) {
    if (check_col >= 0) {
      col_bound_change =
          numreductions == 1 ||
          postsolve_stack.debug_prev_col_lower !=
              model->col_lower_[check_col] ||
          postsolve_stack.debug_prev_col_upper != model->col_upper_[check_col];
      postsolve_stack.debug_prev_col_lower = model->col_lower_[check_col];
      postsolve_stack.debug_prev_col_upper = model->col_upper_[check_col];
    }
    if (check_row >= 0) {
      row_bound_change =
          numreductions == 1 ||
          postsolve_stack.debug_prev_row_lower !=
              model->row_lower_[check_row] ||
          postsolve_stack.debug_prev_row_upper != model->row_upper_[check_row];
      postsolve_stack.debug_prev_row_lower = model->row_lower_[check_row];
      postsolve_stack.debug_prev_row_upper = model->row_upper_[check_row];
    }
    debug_report = numreductions > postsolve_stack.debug_prev_numreductions;
  }
  if (check_col >= 0 && col_bound_change && debug_report) {
    printf("After reduction %4d: col = %4d[%s] has bounds [%11.4g, %11.4g]\n",
           static_cast<int>(numreductions - 1), static_cast<int>(check_col),
           model->col_names_[check_col].c_str(), model->col_lower_[check_col],
           model->col_upper_[check_col]);
    postsolve_stack.debug_prev_numreductions = numreductions;
  }
  if (check_row >= 0 && row_bound_change && debug_report) {
    printf("After reduction %4d: row = %4d[%s] has bounds [%11.4g, %11.4g]\n",
           static_cast<int>(numreductions - 1), static_cast<int>(check_row),
           model->row_names_[check_row].c_str(), model->row_lower_[check_row],
           model->row_upper_[check_row]);
    postsolve_stack.debug_prev_numreductions = numreductions;
  }

  if ((numreductions & 1023u) == 0 && !finishing_after_time_stop_)
    HPRESOLVE_CHECKED_CALL(checkTimeLimit());

  if (matrix_edits_ > matrix_edit_limit_) return Result::kStopped;
  return numreductions >= reductionLimit ? Result::kStopped : Result::kOk;
}

void HPresolve::storeCurrentProblemSize() {
  oldNumCol = model->num_col_ - numDeletedCols;
  oldNumRow = model->num_row_ - numDeletedRows;
}

double HPresolve::problemSizeReduction() const {
  double colReduction =
      100.0 *
      static_cast<double>(oldNumCol - (model->num_col_ - numDeletedCols)) /
      oldNumCol;
  double rowReduction =
      100.0 *
      static_cast<double>(oldNumRow - (model->num_row_ - numDeletedRows)) /
      oldNumRow;

  return std::max(rowReduction, colReduction);
}

void HPresolve::computeColBounds(HighsInt col, HighsInt boundCol,
                                 double boundColValue,
                                 HighsInt boundColCoeffPattern,
                                 double* lowerBound, double* upperBound,
                                 double* worstCaseLowerBound,
                                 double* worstCaseUpperBound) {
  assert(!colDeleted[col]);
  assert(boundCol == -1 || !colDeleted[boundCol]);
  assert(col != boundCol);

  // return if nothing to do
  if (lowerBound == nullptr && upperBound == nullptr &&
      worstCaseLowerBound == nullptr && worstCaseUpperBound == nullptr)
    return;

  // lambda for skipping non-zeros
  auto skipNonZero = [&](HighsInt row, double val) {
    bool lowerRequested =
        lowerBound != nullptr || worstCaseLowerBound != nullptr;
    bool upperRequested =
        upperBound != nullptr || worstCaseUpperBound != nullptr;
    bool hasLower = yieldsImpliedLowerBound(row, val);
    bool hasUpper = yieldsImpliedUpperBound(row, val);
    return ((!upperRequested && lowerRequested && !hasLower) ||
            (!lowerRequested && upperRequested && !hasUpper) ||
            (upperRequested && lowerRequested && !hasLower && !hasUpper));
  };

  // struct for storing non-zeros
  struct nonZeros {
    HighsInt row;
    double jval;
    double kval;
  };

  std::vector<nonZeros> nzs;
  nzs.reserve(colsize[col]);

  auto storeTriplet = [&](HighsInt row, double jval, double kval) {
    // are coefficients required to have the same or opposite signs?
    // otherColCoeffPattern =  0: accept any coefficient pair
    // otherColCoeffPattern =  1: accept coefficients with same signs
    // otherColCoeffPattern = -1: accept coefficients with opposite signs
    if (boundColCoeffPattern != 0 &&
        std::signbit(jval) != std::signbit(boundColCoeffPattern * kval))
      return;
    nzs.push_back({row, jval, kval});
  };

  // store triplets (row, nonzero, nonzero) in a vector to speed up bound
  // computation
  if (boundCol != -1) {
    if (colsize[col] < colsize[boundCol]) {
      for (const auto& colNz : getColumnVector(col)) {
        // skip non-zero if it does not yield requested bounds
        if (skipNonZero(colNz.index(), colNz.value())) continue;
        HighsInt nzPos = findNonzero(colNz.index(), boundCol);
        if (nzPos == -1) continue;
        storeTriplet(colNz.index(), colNz.value(), Avalue[nzPos]);
      }
    } else {
      for (const auto& colNz : getColumnVector(boundCol)) {
        HighsInt nzPos = findNonzero(colNz.index(), col);
        if (nzPos == -1) continue;
        // skip non-zero if it does not yield requested bounds
        if (skipNonZero(colNz.index(), Avalue[nzPos])) continue;
        storeTriplet(colNz.index(), Avalue[nzPos], colNz.value());
      }
    }
  } else {
    for (const auto& colNz : getColumnVector(col)) {
      // skip non-zero if it does not yield requested bounds
      if (skipNonZero(colNz.index(), colNz.value())) continue;
      nzs.push_back({colNz.index(), colNz.value(), -kHighsInf});
    }
  }

  // initialise bounds
  if (lowerBound != nullptr) *lowerBound = -kHighsInf;
  if (upperBound != nullptr) *upperBound = kHighsInf;
  if (worstCaseLowerBound != nullptr) *worstCaseLowerBound = -kHighsInf;
  if (worstCaseUpperBound != nullptr) *worstCaseUpperBound = kHighsInf;

  // lambda for actual bound computation
  auto computeBound = [&](const nonZeros& triplet, double rhs,
                          HighsInt direction, bool isLowerBound,
                          bool isWorstCaseBound) {
    HighsCDouble residual;
    if ((direction > 0 && !isWorstCaseBound) ||
        (direction < 0 && isWorstCaseBound)) {
      residual = isWorstCaseBound ? impliedRowBounds.getResidualSumLower(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue)
                                  : impliedRowBounds.getResidualSumLowerOrig(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue);
      if (residual == -kHighsInf) return std::copysign(kHighsInf, triplet.jval);
    } else {
      residual = isWorstCaseBound ? impliedRowBounds.getResidualSumUpper(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue)
                                  : impliedRowBounds.getResidualSumUpperOrig(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue);
      if (residual == kHighsInf) return -std::copysign(kHighsInf, triplet.jval);
    }
    double bound = static_cast<double>(
        (static_cast<HighsCDouble>(rhs) - residual) / triplet.jval);
    // round bounds on integer columns. implied bounds hold for every feasible
    // solution, so rounding them with the primal feasibility tolerance is
    // safe. worst-case bounds are values at which the row is satisfied for any
    // values of the other columns, and the column may be fixed to them. moving
    // the column past such a bound by delta can violate the row by
    // |jval| * delta, so the tolerance is divided by |jval| to keep the
    // violation within the primal feasibility tolerance.
    if (model->integrality_[col] != HighsVarType::kContinuous) {
      double tol = isWorstCaseBound
                       ? primal_feastol / std::max(1.0, std::abs(triplet.jval))
                       : primal_feastol;
      bound = isLowerBound ? std::ceil(bound - tol) : std::floor(bound + tol);
    }
    return bound;
  };

  // lambda for updating tightest bounds
  auto updateBounds = [&](const nonZeros& triplet, double rhs,
                          HighsInt direction) {
    if (direction * rhs == kHighsInf) return;
    if (direction * triplet.jval < 0) {
      // lower bounds
      if (lowerBound != nullptr)
        *lowerBound = std::max(
            *lowerBound, computeBound(triplet, rhs, direction, true, false));
      if (worstCaseLowerBound != nullptr && *worstCaseLowerBound != kHighsInf)
        *worstCaseLowerBound =
            std::max(*worstCaseLowerBound,
                     computeBound(triplet, rhs, direction, true, true));
    } else {
      // upper bounds
      if (upperBound != nullptr)
        *upperBound = std::min(
            *upperBound, computeBound(triplet, rhs, direction, false, false));
      if (worstCaseUpperBound != nullptr && *worstCaseUpperBound != -kHighsInf)
        *worstCaseUpperBound =
            std::min(*worstCaseUpperBound,
                     computeBound(triplet, rhs, direction, false, true));
    }
  };

  // compute bounds
  for (const auto& triplet : nzs) {
    // compute bounds using right-hand side (direction = 1) and left-hand side
    // (direction = -1)
    updateBounds(triplet, model->row_upper_[triplet.row], HighsInt{1});
    updateBounds(triplet, model->row_lower_[triplet.row], HighsInt{-1});
  }
}

template <typename storageFormat>
HighsCDouble HPresolve::computeDynamism(
    const HighsMatrixSlice<storageFormat>& vector) {
  double minAbsCoef = kHighsInf;
  double maxAbsCoef = -kHighsInf;
  for (const auto& nonzero : vector) {
    double absCoef = std::abs(nonzero.value());
    minAbsCoef = std::min(minAbsCoef, absCoef);
    maxAbsCoef = std::max(maxAbsCoef, absCoef);
  }
  return static_cast<HighsCDouble>(maxAbsCoef) /
         static_cast<HighsCDouble>(minAbsCoef);
}

bool HPresolve::silentLog() const {
  return mipsolver && mipsolver->mipdata_->numRestarts > 0;
}

HighsModelStatus HPresolve::run(HighsPostsolveStack& postsolve_stack) {
  runPostsolveStack = &postsolve_stack;
  presolve_status_ = HighsPresolveStatus::kNotSet;
  shrinkProblemEnabled = true;
  postsolve_stack.debug_prev_numreductions = 0;
  postsolve_stack.debug_prev_col_lower = 0;
  postsolve_stack.debug_prev_col_upper = 0;
  postsolve_stack.debug_prev_row_lower = 0;
  postsolve_stack.debug_prev_row_upper = 0;
  // Presolve should only be called with a model that has a non-empty
  // constraint matrix unless it has no rows
  assert(model->a_matrix_.numNz() || model->num_row_ == 0);
  auto reportReductions = [&]() {
    if (options->presolve != kHighsOffString &&
        reductionLimit < kHighsSize_tInf) {
      highsLogUser(options->log_options, HighsLogType::kInfo,
                   "Presolve performed %" PRId64 " of %" PRId64
                   " permitted reductions\n",
                   postsolve_stack.numReductions(), reductionLimit);
    }
  };
  switch (presolve(postsolve_stack)) {
    case Result::kStopped:
    case Result::kOk:
      break;
    case Result::kPrimalInfeasible:
      presolve_status_ = HighsPresolveStatus::kInfeasible;
      reportReductions();
      return HighsModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = HighsPresolveStatus::kUnboundedOrInfeasible;
      reportReductions();
      return HighsModelStatus::kUnboundedOrInfeasible;
  }
  reportReductions();

  // The committing release inside shrinkProblem can detect (primal)
  // infeasibility -- handle it like the presolve() statuses above.
  switch (shrinkProblem(postsolve_stack)) {
    case Result::kStopped:
    case Result::kOk:
      break;
    case Result::kPrimalInfeasible:
      presolve_status_ = HighsPresolveStatus::kInfeasible;
      return HighsModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = HighsPresolveStatus::kUnboundedOrInfeasible;
      return HighsModelStatus::kUnboundedOrInfeasible;
  }

  if (mipsolver != nullptr) {
    mipsolver->mipdata_->cliquetable.setPresolveFlag(false);
    mipsolver->mipdata_->cliquetable.setMaxEntries(numNonzeros());
    mipsolver->mipdata_->getDomain().addCutpool(
        mipsolver->mipdata_->getCutPool());
    mipsolver->mipdata_->getDomain().addConflictPool(
        mipsolver->mipdata_->getConflictPool());

    if (mipsolver->mipdata_->numRestarts != 0) {
      std::vector<HighsInt> cutinds;
      std::vector<double> cutvals;
      cutinds.reserve(model->num_col_);
      cutvals.reserve(model->num_col_);
      HighsInt numcuts = 0;
      for (HighsInt i = model->num_row_ - 1; i >= 0; --i) {
        // Presolve compacts rows in order. The temporary cuts follow both
        // the original and appended model rows.
        if (!postsolve_stack.isCutRow(i)) break;

        // row is a cut, remove it from matrix but add to cutpool
        ++numcuts;
        storeRow(i);
        cutinds.clear();
        cutvals.clear();
        for (HighsInt j : rowpositions) {
          cutinds.push_back(Acol[j]);
          cutvals.push_back(Avalue[j]);
        }

        const bool hasUpper = std::isfinite(model->row_upper_[i]);
        const double rhs =
            hasUpper ? model->row_upper_[i] : model->row_lower_[i];
        if (std::isfinite(rhs))
          mipsolver->mipdata_->getCutPool().addCut(
              *mipsolver, cutinds.data(), cutvals.data(), cutinds.size(), rhs,
              hasUpper ? HighsCutSense::kLe : HighsCutSense::kGe,
              rowsizeInteger[i] + rowsizeImplInt[i] == rowsize[i] &&
                  rowCoefficientsIntegral(i, 1.0),
              true, false, false);

        markRowDeleted(i);
        for (HighsInt j : rowpositions) unlink(j);
      }

      model->num_row_ -= numcuts;
      model->row_lower_.resize(model->num_row_);
      model->row_upper_.resize(model->num_row_);
      model->row_names_.resize(model->num_row_);
    }
  }

  toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
        model->a_matrix_.start_);

  if (model->num_col_ == 0) {
    // Reduced to empty
    if (mipsolver) {
      if (model->offset_ > mipsolver->mipdata_->upper_limit) {
        presolve_status_ = HighsPresolveStatus::kInfeasible;
        return HighsModelStatus::kInfeasible;
      }
      mipsolver->mipdata_->lower_bound = 0;
    } else {
      // An LP with no columns must have no rows, unless the reduction
      // limit has been reached. As exposed when studying 2326. The matrix
      // edit limit (setPresolveWorkLimit) and the time limit are further
      // early stops that can leave rows without columns (a stop after the
      // last column is removed and before its empty rows are): they take
      // the same fallback, so the original LP is solved
      const bool num_row_ok = model->num_row_ == 0 ||
                              postsolve_stack.numReductions() >= reductionLimit;
      assert(num_row_ok || matrix_edits_ > matrix_edit_limit_ ||
             time_limit_stopped_);
      if (!num_row_ok) {
        presolve_status_ = HighsPresolveStatus::kNotPresolved;
        return HighsModelStatus::kNotset;
      }
    }
    presolve_status_ = HighsPresolveStatus::kReducedToEmpty;
    // Make sure that zero row activity from the columnless model is
    // consistent with the bounds
    return zeroRowActivityFeasible() ? HighsModelStatus::kOptimal
                                     : HighsModelStatus::kInfeasible;
  } else if (postsolve_stack.numReductions() > 0) {
    // Reductions performed
    presolve_status_ = HighsPresolveStatus::kReduced;
  } else {
    // No reductions performed
    presolve_status_ = HighsPresolveStatus::kNotReduced;
  }

  if (!mipsolver && options->use_implied_bounds_from_presolve)
    setRelaxedImpliedBounds();

  assert(presolve_status_ != HighsPresolveStatus::kNotSet);
  return HighsModelStatus::kNotset;
}

void HPresolve::computeIntermediateMatrix(std::vector<HighsInt>& flagRow,
                                          std::vector<HighsInt>& flagCol,
                                          size_t& numreductions) {
  shrinkProblemEnabled = false;
  HighsPostsolveStack stack;
  stack.initializeIndexMaps(flagRow.size(), flagCol.size());
  setReductionLimit(numreductions);
  presolve(stack);
  numreductions = stack.numReductions();

  toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
        model->a_matrix_.start_);

  for (HighsInt i = 0; i != model->num_row_; ++i)
    flagRow[i] = 1 - rowDeleted[i];
  for (HighsInt i = 0; i != model->num_col_; ++i)
    flagCol[i] = 1 - colDeleted[i];
}

HPresolve::Result HPresolve::removeDependentEquations(
    HighsPostsolveStack& postsolve_stack) {
  assert(analysis_.allow_rule_[kPresolveRuleDependentEquations]);
  const bool logging_on = analysis_.logging_on_;
  EquationReadScope eqReadScope(*this);
  if (equations.empty()) return Result::kOk;

  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleDependentEquations);

  HighsSparseMatrix matrix;
  matrix.num_col_ = equations.size();
  matrix.num_row_ = model->num_col_ + 1;
  matrix.start_.resize(matrix.num_col_ + 1);
  matrix.start_[0] = 0;
  const HighsInt maxCapacity = numNonzeros() + matrix.num_col_;
  matrix.value_.reserve(maxCapacity);
  matrix.index_.reserve(maxCapacity);

  std::vector<HighsInt> eqSet(matrix.num_col_);
  HighsInt i = 0;
  for (const std::pair<HighsInt, HighsInt>& p : equations) {
    HighsInt eq = p.second;
    eqSet[i++] = eq;

    // add entries of equation
    for (const HighsSliceNonzero& nonz : getRowVector(eq)) {
      matrix.value_.push_back(nonz.value());
      matrix.index_.push_back(nonz.index());
    }

    // add entry for artificial rhs column
    if (model->row_lower_[eq] != 0.0) {
      matrix.value_.push_back(model->row_lower_[eq]);
      matrix.index_.push_back(model->num_col_);
    }

    matrix.start_[i] = matrix.value_.size();
  }
  std::vector<HighsInt> colSet(matrix.num_col_);
  std::iota(colSet.begin(), colSet.end(), 0);
  HFactor factor;
  factor.setup(matrix, colSet);
  // Set up a time limit to prevent the redundant rows factorization
  // taking forever.
  //
  // Allow no more than 1% of the time limit to be spent on removing
  // dependent equations, but ensure that there is some limit since
  // options->time_limit is infinity by default
  //
  // ToDo: This is strictly non-deterministic, but so conservative
  // that it'll only reap the cases when factor.build never finishes
  const double time_limit =
      std::max(1.0, std::min(0.01 * options->time_limit, 1000.0));
  factor.setTimeLimit(time_limit);
  const bool silent = silentLog();
  // Determine rank deficiency of the equations
  if (!silent)
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 "Dependent equations search running on %d equations with time "
                 "limit of %.2fs\n",
                 static_cast<int>(matrix.num_col_), time_limit);
  double time_taken = -this->timer->read();
  HighsInt build_return = factor.build();
  time_taken += this->timer->read();
  if (build_return == kBuildKernelReturnTimeout) {
    // HFactor::build has timed out, so just return
    if (!silent)
      highsLogUser(options->log_options, HighsLogType::kInfo,
                   "Dependent equations search terminated after %.3gs due to "
                   "expected time exceeding limit\n",
                   time_taken);
    analysis_.logging_on_ = logging_on;
    if (logging_on)
      analysis_.stopPresolveRuleLog(kPresolveRuleDependentFreeCols);
    return Result::kOk;
  } else {
    double pct_off_timeout =
        1e2 * std::fabs(time_taken - time_limit) / time_limit;
    if (!silent && pct_off_timeout < 1.0)
      highsLogUser(options->log_options, HighsLogType::kWarning,
                   "Dependent equations search finished within %.2f%% of limit "
                   "of %.2fs: "
                   "risk of non-deterministic behaviour if solve is repeated\n",
                   pct_off_timeout, time_limit);
  }
  // build_return as rank_deficiency must be valid
  assert(build_return >= 0);
  const HighsInt rank_deficiency = build_return;
  // Analyse what's been removed
  HighsInt num_removed_row = 0;
  HighsInt num_removed_nz = 0;
  HighsInt num_fictitious_rows_skipped = 0;
  for (HighsInt k = 0; k < rank_deficiency; k++) {
    if (factor.var_with_no_pivot[k] >= 0) {
      HighsInt redundant_row = eqSet[factor.var_with_no_pivot[k]];
      num_removed_row++;
      num_removed_nz += rowsize[redundant_row];
      postsolve_stack.redundantRow(redundant_row);
      removeRow(redundant_row);
    } else {
      num_fictitious_rows_skipped++;
    }
  }
  if (!silent)
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 "Dependent equations search removed %d rows and %d nonzeros "
                 "in %.2fs (limit = %.2fs)\n",
                 static_cast<int>(num_removed_row),
                 static_cast<int>(num_removed_nz), time_taken, time_limit);
  if (num_fictitious_rows_skipped)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                ", avoiding %d fictitious rows",
                static_cast<int>(num_fictitious_rows_skipped));
  highsLogDev(options->log_options, HighsLogType::kInfo, "\n");

  analysis_.logging_on_ = logging_on;
  if (logging_on)
    analysis_.stopPresolveRuleLog(kPresolveRuleDependentEquations);
  return Result::kOk;
}

HPresolve::Result HPresolve::removeDependentFreeCols(
    HighsPostsolveStack& postsolve_stack) {
  return Result::kOk;

  // Commented out unreachable code
  //  assert(analysis_.allow_rule_[kPresolveRuleDependentFreeCols]);
  //  const bool logging_on = analysis_.logging_on_;
  //  if (logging_on)
  //    analysis_.startPresolveRuleLog(kPresolveRuleDependentFreeCols);
  //
  //  // todo the postsolve step does not work properly
  //  std::vector<HighsInt> freeCols;
  //  freeCols.reserve(model->num_col_);
  //
  //  for (HighsInt i = 0; i < model->num_col_; ++i) {
  //    if (colDeleted[i]) continue;
  //    if (model->col_lower_[i] == -kHighsInf && model->col_upper_[i] ==
  //    kHighsInf)
  //      freeCols.push_back(i);
  //  }
  //
  //  if (freeCols.empty()) return Result::kOk;
  //
  //  HighsSparseMatrix matrix;
  //  matrix.num_col_ = freeCols.size();
  //  highsLogDev(options->log_options, HighsLogType::kInfo,
  //              "HPresolve::removeDependentFreeCols Got %d free cols, checking
  //              " "for dependent free cols\n", (int)matrix.num_col_);
  //  matrix.num_row_ = model->num_row_ + 1;
  //  matrix.start_.resize(matrix.num_col_ + 1);
  //  matrix.start_[0] = 0;
  //  const HighsInt maxCapacity = numNonzeros() + matrix.num_col_;
  //  matrix.value_.reserve(maxCapacity);
  //  matrix.index_.reserve(maxCapacity);
  //
  //  for (HighsInt i = 0; i < matrix.num_col_; ++i) {
  //    HighsInt col = freeCols[i];
  //    // add entries of free column
  //    for (const HighsSliceNonzero& nonz : getColumnVector(col)) {
  //      matrix.value_.push_back(nonz.value());
  //      matrix.index_.push_back(nonz.index());
  //    }
  //
  //    // add entry for artificial cost row
  //    if (model->col_cost_[col] != 0.0) {
  //      matrix.value_.push_back(model->col_cost_[col]);
  //      matrix.index_.push_back(model->num_row_);
  //    }
  //
  //    matrix.start_[i + 1] = matrix.value_.size();
  //  }
  //  std::vector<HighsInt> colSet(matrix.num_col_);
  //  std::iota(colSet.begin(), colSet.end(), 0);
  //  HFactor factor;
  //  factor.setup(matrix, colSet);
  //  HighsInt rank_deficiency = factor.build();
  //  // Must not have timed out
  //  assert(rank_deficiency >= 0);
  //  highsLogDev(options->log_options, HighsLogType::kInfo,
  //              "HPresolve::removeDependentFreeCols Got %d free cols, checking
  //              " "for dependent free cols\n", (int)matrix.num_col_);
  //  // Analyse what's been removed
  //  HighsInt num_removed_row = 0;
  //  HighsInt num_removed_nz = 0;
  //  HighsInt num_fictitious_cols_skipped = 0;
  //  for (HighsInt k = 0; k < rank_deficiency; k++) {
  //    if (factor.var_with_no_pivot[k] >= 0) {
  //      HighsInt redundant_col = freeCols[factor.var_with_no_pivot[k]];
  //      num_removed_nz += colsize[redundant_col];
  //      fixColToZero(postsolve_stack, redundant_col);
  //    } else {
  //      num_fictitious_cols_skipped++;
  //    }
  //  }
  //  highsLogDev(
  //      options->log_options, HighsLogType::kInfo,
  //      "HPresolve::removeDependentFreeCols Removed %d rows and %d nonzeros",
  //      (int)num_removed_row, (int)num_removed_nz);
  //  if (num_fictitious_cols_skipped)
  //    highsLogDev(options->log_options, HighsLogType::kInfo,
  //                ", avoiding %d fictitious rows",
  //                (int)num_fictitious_cols_skipped);
  //  highsLogDev(options->log_options, HighsLogType::kInfo, "\n");
  //
  //  analysis_.logging_on_ = logging_on;
  //  if (logging_on)
  //  analysis_.stopPresolveRuleLog(kPresolveRuleDependentFreeCols);
  //
  //  return Result::kOk;
}

HPresolve::Result HPresolve::aggregator(HighsPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.aggregatorT);
  assert(analysis_.allow_rule_[kPresolveRuleAggregator]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleAggregator);
  substitutionOpportunities.erase(
      std::remove_if(substitutionOpportunities.begin(),
                     substitutionOpportunities.end(),
                     [&](const std::pair<HighsInt, HighsInt>& p) {
                       HighsInt row = p.first;
                       HighsInt col = p.second;
                       return rowDeleted[row] || colDeleted[col] ||
                              !isImpliedFree(col) || !isDualImpliedFree(row);
                     }),
      substitutionOpportunities.end());

  pdqsort(
      substitutionOpportunities.begin(), substitutionOpportunities.end(),
      [&](const std::pair<HighsInt, HighsInt>& nz1,
          const std::pair<HighsInt, HighsInt>& nz2) {
        HighsInt minLen1 = std::min(rowsize[nz1.first], colsize[nz1.second]);
        HighsInt minLen2 = std::min(rowsize[nz2.first], colsize[nz2.second]);
        if (minLen1 == 2 && minLen2 != 2) return true;
        if (minLen2 == 2 && minLen1 != 2) return false;

        int64_t sizeProd1 = int64_t(rowsize[nz1.first]) * colsize[nz1.second];
        int64_t sizeProd2 = int64_t(rowsize[nz2.first]) * colsize[nz2.second];
        if (sizeProd1 < sizeProd2) return true;
        if (sizeProd2 < sizeProd1) return false;
        if (minLen1 < minLen2) return true;
        if (minLen2 < minLen1) return false;

        return std::make_tuple(HighsHashHelpers::hash(std::make_pair(
                                   uint32_t(nz1.first), uint32_t(nz1.second))),
                               nz1.first, nz1.second) <
               std::make_tuple(HighsHashHelpers::hash(std::make_pair(
                                   uint32_t(nz2.first), uint32_t(nz2.second))),
                               nz2.first, nz2.second);
      });

  HighsInt nfail = 0;
  for (size_t i = 0; i < substitutionOpportunities.size(); ++i) {
    HighsInt row = substitutionOpportunities[i].first;
    HighsInt col = substitutionOpportunities[i].second;

    if (rowDeleted[row] || colDeleted[col] || !isImpliedFree(col) ||
        !isDualImpliedFree(row) || isComplMember(col) || isComplRow(row) ||
        (dualReductionsBanned() && !isEquation(row))) {
      // Complementarity: a complementarity row must never be the pivot (it
      // is branched on and would be deleted), and substitution through a
      // non-equation row rests on implied row-dual bounds from the leader
      // objective -- a dual reduction, unsound while complementarity is
      // enforced outside the LP.  Equation pivots are exact and stay allowed.
      substitutionOpportunities[i].first = -1;
      continue;
    }

    HighsInt nzPos = findNonzero(row, col);
    if (nzPos == -1) {
      substitutionOpportunities[i].first = -1;
      continue;
    }
    if (model->integrality_[col] == HighsVarType::kInteger) {
      StatusResult impliedIntegral = isImpliedIntegral(col);
      HPRESOLVE_CHECKED_CALL(static_cast<Result>(impliedIntegral));
      if (!impliedIntegral) continue;
    }

    // in the case where the row has length two or the column has length two
    // we always do the substitution since the fillin can never be problematic
    if (rowsize[row] == 2 || colsize[col] == 2) {
      storeRow(row);
      substituteFreeCol(postsolve_stack, row, col, true);
      substitutionOpportunities[i].first = -1;
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
      continue;
    }

    double maxVal = rowsize[row] < colsize[col] ? getMaxAbsRowVal(row)
                                                : getMaxAbsColVal(col);
    if (std::fabs(Avalue[nzPos]) < maxVal * options->presolve_pivot_threshold) {
      maxVal = rowsize[row] < colsize[col] ? getMaxAbsColVal(col)
                                           : getMaxAbsRowVal(row);
      if (std::fabs(Avalue[nzPos]) <
          maxVal * options->presolve_pivot_threshold) {
        substitutionOpportunities[i].first = -1;
        continue;
      }
    }

    storeRow(row);
    HighsInt fillin = -(rowsize[row] + colsize[col] - 1);
    for (const auto& nz : getColumnVector(col)) {
      if (nz.index() == row) continue;
      fillin += countFillin(nz.index());

      if (fillin > options->presolve_substitution_maxfillin) break;
    }

    if (fillin > options->presolve_substitution_maxfillin) {
      ++nfail;
      // if the fill in is too much for multiple tries, then we stop
      // as this indicates that the rows/columns are becoming too dense
      // for substitutions
      if (nfail == 3) break;
      continue;
    }

    nfail = 0;
    substituteFreeCol(postsolve_stack, row, col, true);
    substitutionOpportunities[i].first = -1;
    HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  substitutionOpportunities.erase(
      std::remove_if(
          substitutionOpportunities.begin(), substitutionOpportunities.end(),
          [](const std::pair<HighsInt, HighsInt>& p) { return p.first == -1; }),
      substitutionOpportunities.end());

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleAggregator);
  return Result::kOk;
}

void HPresolve::substitute(HighsInt substcol, HighsInt staycol, double offset,
                           double scale) {
  // Complementarity-member columns are never chosen as the substituted column.
  assert(!isComplMember(substcol));
  // Preserve explicit integrality, i.e., upgrade implied integral
  // column if it is substituting an integral column. Pair members are never
  // implied integer, so this never changes a pair member's type.
  if (model->integrality_[substcol] == HighsVarType::kInteger &&
      model->integrality_[staycol] == HighsVarType::kImplicitInteger) {
    model->integrality_[staycol] = HighsVarType::kInteger;
    for (const HighsSliceNonzero& nonzero : getColumnVector(staycol)) {
      ++rowsizeInteger[nonzero.index()];
      --rowsizeImplInt[nonzero.index()];
    }
  }

  // substitute the column in each row where it occurs
  for (HighsInt coliter = colhead[substcol]; coliter != -1;) {
    HighsInt colrow = Arow[coliter];
    double colval = Avalue[coliter];
    // walk to the next position before doing any modifications, because
    // the current position will be deleted in the loop below
    assert(Acol[coliter] == substcol);
    HighsInt colpos = coliter;
    coliter = Anext[coliter];
    assert(!rowDeleted[colrow]);
    unlink(colpos);

    // adjust the sides
    if (model->row_lower_[colrow] != -kHighsInf)
      model->row_lower_[colrow] -= colval * offset;

    if (model->row_upper_[colrow] != kHighsInf)
      model->row_upper_[colrow] -= colval * offset;

    addToMatrix(colrow, staycol, scale * colval);
    // printf("after substitution: ");
    // debugPrintRow(colrow);

    // check if this is an equation row and it now has a different size
    reinsertEquation(colrow);
  }

  // substitute column in the objective function
  if (model->col_cost_[substcol] != 0.0) {
    model->offset_ += model->col_cost_[substcol] * offset;
    assert(std::isfinite(model->offset_));

    model->col_cost_[staycol] += scale * model->col_cost_[substcol];
    complC5TouchCol(staycol);

    if (std::abs(model->col_cost_[staycol]) <= options->small_matrix_value)
      model->col_cost_[staycol] = 0.0;
    model->col_cost_[substcol] = 0.0;
  }
}

HPresolve::Result HPresolve::fixColToLower(HighsPostsolveStack& postsolve_stack,
                                           HighsInt col) {
  double fixval = model->col_lower_[col];
  if (fixval == -kHighsInf) return Result::kDualInfeasible;

  // printf("fixing column %" HIGHSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtLower(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return Result::kOk;
}

HPresolve::Result HPresolve::fixColToUpper(HighsPostsolveStack& postsolve_stack,
                                           HighsInt col) {
  double fixval = model->col_upper_[col];
  if (fixval == kHighsInf) return Result::kDualInfeasible;

  // printf("fixing column %" HIGHSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtUpper(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return Result::kOk;
}

void HPresolve::fixColToZero(HighsPostsolveStack& postsolve_stack,
                             HighsInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtZero(col, model->col_cost_[col],
                                 getColumnVector(col));
  removeFixedCol(col, 0.0);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
}

void HPresolve::removeRow(HighsInt row) {
  // Record WHY a complementarity row is being deleted, while the answer is
  // still knowable.  dropResolvedComplementarityPairs cannot re-derive it: it
  // runs after a batch of reductions, by which point the row's bounds no
  // longer describe its state here.  (measurement: docs/internal/misc.md)
  if (hasComplementarity() && isComplRow(row)) {
    if (complRowDeletedResolved.size() < static_cast<size_t>(model->num_row_))
      complRowDeletedResolved.resize(model->num_row_, 0);
    const HighsInt lam = rowComplDual[row];
    const bool dual_pinned =
        lam >= 0 && model->col_upper_[lam] <= primal_feastol;
    complRowDeletedResolved[row] =
        (dual_pinned || isEquation(row)) ? uint8_t{1} : uint8_t{2};
  }

  assert(row >= 0);
  assert(static_cast<size_t>(row) < rowroot.size());
  // first mark the row as logically deleted, so that it is not register as
  // singleton row upon removing its nonzeros
  markRowDeleted(row);
  storeRow(row);
  for (HighsInt rowiter : rowpositions) {
    assert(Arow[rowiter] == row);
    unlink(rowiter);
  }
}

void HPresolve::removeFixedCol(HighsInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  removeFixedCol(col, model->col_lower_[col]);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
}

void HPresolve::removeFixedCol(HighsInt col, double fixval) {
  // remember the fix value of a complementarity member: it decides whether
  // its pair is resolved (zero) or forces the partner to zero (positive) --
  // see releaseResolvedComplementarityPairs
  if (isComplMember(col)) complColFixValue[col] = fixval;
  // mark the column as deleted first so that it is not registered as singleton
  // column upon removing its non-zeros
  markColDeleted(col);

  for (HighsInt coliter = colhead[col]; coliter != -1;) {
    HighsInt colrow = Arow[coliter];
    double colval = Avalue[coliter];
    assert(Acol[coliter] == col);

    HighsInt colpos = coliter;
    coliter = Anext[coliter];

    if (model->row_lower_[colrow] != -kHighsInf)
      model->row_lower_[colrow] -= colval * fixval;

    if (model->row_upper_[colrow] != kHighsInf)
      model->row_upper_[colrow] -= colval * fixval;

    unlink(colpos);

    reinsertEquation(colrow);
  }

  model->offset_ += model->col_cost_[col] * fixval;
  assert(std::isfinite(model->offset_));
  model->col_cost_[col] = 0;
}

// The loop tests i < size(): a nested reduction can clear singletonRows
// while the loop runs, and i != size() then runs off its end (upstream
// HiGHS PR 3139).
HPresolve::Result HPresolve::removeRowSingletons(
    HighsPostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonRows.size(); ++i) {
    HighsInt row = singletonRows[i];
    if (rowDeleted[row] || rowsize[row] > 1) continue;
    // row presolve will delegate to rowSingleton() if the row size is 1
    // if the singleton row has become empty it will also remove the row
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
  }

  singletonRows.clear();

  return Result::kOk;
}

// The loop tests i < size(), as removeRowSingletons does (upstream HiGHS
// PR 3139).
HPresolve::Result HPresolve::presolveColSingletons(
    HighsPostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonColumns.size(); ++i) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the singleton column loop"));
    HighsInt col = singletonColumns[i];
    if (colDeleted[col]) continue;
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
  }
  singletonColumns.erase(
      std::remove_if(
          singletonColumns.begin(), singletonColumns.end(),
          [&](HighsInt col) { return colDeleted[col] || colsize[col] > 1; }),
      singletonColumns.end());

  return Result::kOk;
}

HPresolve::Result HPresolve::presolveChangedRows(
    HighsPostsolveStack& postsolve_stack) {
  std::vector<HighsInt> changedRows;
  changedRows.reserve(model->num_row_ - numDeletedRows);
  changedRows.swap(changedRowIndices);
  for (HighsInt row : changedRows) {
    if (rowDeleted[row]) continue;
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
    changedRowFlag[row] = rowDeleted[row];
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::presolveChangedCols(
    HighsPostsolveStack& postsolve_stack) {
  std::vector<HighsInt> changedCols;
  changedCols.reserve(model->num_col_ - numDeletedCols);
  changedCols.swap(changedColIndices);
  for (size_t i = 0; i != changedCols.size(); ++i) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the changed column loop"));
    const HighsInt col = changedCols[i];
    if (colDeleted[col]) continue;
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
    changedColFlag[col] = colDeleted[col];
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::removeDoubletonEquations(
    HighsPostsolveStack& postsolve_stack) {
  EquationReadScope eqReadScope(*this);
  auto eq = equations.begin();
  while (eq != equations.end()) {
    HighsInt eqrow = eq->second;
    assert(!rowDeleted[eqrow]);
    assert(eq->first == rowsize[eqrow]);
    assert(isEquation(eqrow));
    if (rowsize[eqrow] > 2) return Result::kOk;
    // rowPresolve may erase or re-key the entry of eqrow (e.g. removeFixedCol
    // calls reinsertEquation), so continue from a copy of its key
    const auto key = *eq;
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, eqrow));
    eq = rowDeleted[eqrow] ? equations.begin() : equations.upper_bound(key);
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::strengthenInequalities(
    HighsPostsolveStack& postsolve_stack, HighsInt& num_strengthened) {
  ComplTimeScope complTimeScope(complTiming.strengthenT);
  std::vector<int8_t> complementation;
  std::vector<HighsCDouble> reducedcost;
  std::vector<HighsCDouble> upper;
  std::vector<HighsInt> indices;
  std::vector<HighsInt> positions;
  std::vector<HighsInt> stack;
  std::vector<double> coefs;
  std::vector<HighsInt> cover;

  num_strengthened = 0;
  // Check for timeout according to this frequency
  const HighsInt check_time_frequency = 100;

  for (HighsInt row = 0; row != model->num_row_; ++row) {
    if (rowsize[row] <= 1) continue;
    if (isRanged(row)) continue;
    // Complementarity rows must keep their slack function intact:
    // coefficient tightening preserves the feasible SET but turns strictly
    // slack points tight, corrupting the row-pair semantics "row active <=>
    // dual free".
    if (isComplRow(row)) continue;

    // do not run on very dense rows as this could get expensive
    HighsInt rowsize_limit =
        std::max(HighsInt{1000}, (model->num_col_ - numDeletedCols) / 20);
    if (rowsize[row] > rowsize_limit) continue;

    // printf("strengthening knapsack of %" HIGHSINT_FORMAT " vars\n",
    // rowsize[row]);

    HighsCDouble maxviolation;
    HighsCDouble continuouscontribution = 0.0;
    // maximum contribution of negligible terms not used in covers; a term is
    // negligible if its maximum contribution is at most primal_feastol
    HighsCDouble smallcontribution = 0.0;
    double scale;

    if (model->row_lower_[row] != -kHighsInf) {
      // ax >= lb, treat as -ax <= -lb --> -ax + lb <= 0
      maxviolation = model->row_lower_[row];
      scale = -1.0;
    } else {
      // ax <= ub --> ax - ub <= 0
      maxviolation = -model->row_upper_[row];
      scale = 1.0;
    }

    complementation.clear();
    reducedcost.clear();
    upper.clear();
    indices.clear();
    positions.clear();
    complementation.reserve(rowsize[row]);
    reducedcost.reserve(rowsize[row]);
    upper.reserve(rowsize[row]);
    indices.reserve(rowsize[row]);
    positions.reserve(rowsize[row]);
    stack.reserve(rowsize[row]);
    stack.push_back(rowroot[row]);

    bool skiprow = false;

    while (!stack.empty()) {
      // pop element from stack
      HighsInt pos = stack.back();
      stack.pop_back();

      // add non-zeros to stack
      if (ARright[pos] != -1) stack.push_back(ARright[pos]);
      if (ARleft[pos] != -1) stack.push_back(ARleft[pos]);

      // get column index
      HighsInt col = Acol[pos];

      // skip row if a column bound is not finite
      skiprow = model->col_lower_[col] == -kHighsInf ||
                model->col_upper_[col] == kHighsInf;
      if (skiprow) break;

      // compute maximum violation
      // scale =  1:  ax <=  ub --> violation =  ax - ub > 0
      // scale = -1: -ax <= -lb --> violation = -ax + lb > 0
      // this means that for scale = 1 we sum up an upper bound on constraint
      // activity, and for scale = -1 we sum up a lower bound on constraint
      // activity.
      int8_t comp;
      double weight = Avalue[pos] * scale;
      HighsCDouble ub = static_cast<HighsCDouble>(model->col_upper_[col]) -
                        static_cast<HighsCDouble>(model->col_lower_[col]);
      if (weight > 0) {
        comp = 1;
        maxviolation +=
            static_cast<HighsCDouble>(model->col_upper_[col]) * weight;
      } else {
        comp = -1;
        maxviolation +=
            static_cast<HighsCDouble>(model->col_lower_[col]) * weight;
        weight = -weight;
      }

      if (model->integrality_[col] == HighsVarType::kContinuous) {
        continuouscontribution += weight * ub;
        continue;
      }

      if (weight * ub <= primal_feastol) {
        smallcontribution += weight * ub;
        continue;
      }

      indices.push_back(static_cast<HighsInt>(reducedcost.size()));
      positions.push_back(pos);
      reducedcost.push_back(weight);
      complementation.push_back(comp);
      upper.push_back(ub);
    }

    // Check for timeout according to frequency, unless a particularly
    // dense row has just been analysed
    if ((row & check_time_frequency) == 0 || 10 * rowsize[row] > rowsize_limit)
      HPRESOLVE_CHECKED_CALL(checkTimeLimit());

    if (skiprow) {
      stack.clear();
      continue;
    }

    // maxviolation <= 0 implies that the constraint is redundant:
    // scale =  1: upper bound on activity <= model->row_upper_[row]
    // scale = -1: model->row_lower_[row]  <= lower bound on activity
    if (maxviolation <= primal_feastol) {
      HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
      continue;
    }

    const double smallVal =
        std::max(100 * primal_feastol,
                 primal_feastol * static_cast<double>(maxviolation));
    while (true) {
      if (maxviolation - continuouscontribution - smallcontribution <=
              smallVal ||
          indices.empty())
        break;

      pdqsort(indices.begin(), indices.end(), [&](HighsInt i1, HighsInt i2) {
        return std::make_pair(reducedcost[i1], i1) >
               std::make_pair(reducedcost[i2], i2);
      });

      HighsCDouble lambda =
          maxviolation - continuouscontribution - smallcontribution;

      cover.clear();
      cover.reserve(indices.size());

      for (size_t i = indices.size(); i > 0; --i) {
        HighsInt index = indices[i - 1];
        HighsCDouble delta = upper[index] * reducedcost[index];

        if (upper[index] <= 1000.0 && reducedcost[index] > smallVal &&
            lambda - delta <= smallVal)
          cover.push_back(index);
        else
          lambda -= delta;
      }

      if (cover.empty() || lambda <= smallVal) break;

      HighsInt alpos = *std::min_element(
          cover.begin(), cover.end(), [&](HighsInt i1, HighsInt i2) {
            if (reducedcost[i1] <= 1e-3 || reducedcost[i2] <= 1e-3)
              return reducedcost[i1] > reducedcost[i2];
            return reducedcost[i1] < reducedcost[i2];
          });

      HighsCDouble al = reducedcost[alpos];
      coefs.resize(cover.size());
      HighsCDouble coverrhs = max(ceil(lambda / al - primal_feastol), 1.0);
      HighsCDouble slackupper = -coverrhs;

      HighsCDouble step = kHighsInf;
      for (size_t i = 0; i != cover.size(); ++i) {
        coefs[i] =
            static_cast<double>(ceil(min(reducedcost[cover[i]], lambda) / al -
                                     options->small_matrix_value));
        slackupper += upper[cover[i]] * coefs[i];
        step = min(step, reducedcost[cover[i]] / coefs[i]);
      }
      assert(slackupper >= 0.0);
      step = min(step, maxviolation / coverrhs);
      maxviolation -= step * coverrhs;

      // only the cover members' reduced costs change, so only they can become
      // negligible; move their maximum contribution to smallcontribution and
      // set their reduced cost to zero, so that they are removed below
      for (size_t i = 0; i != cover.size(); ++i) {
        HighsInt index = cover[i];
        reducedcost[index] -= step * coefs[i];
        if (reducedcost[index] * upper[index] <= primal_feastol) {
          if (reducedcost[index] > 0.0)
            smallcontribution += reducedcost[index] * upper[index];
          reducedcost[index] = 0.0;
        }
      }

      // terms with non-positive reduced cost contribute nothing
      indices.erase(
          std::remove_if(indices.begin(), indices.end(),
                         [&](HighsInt i) { return reducedcost[i] <= 0.0; }),
          indices.end());
      if (step * slackupper <= primal_feastol) {
        smallcontribution += step * slackupper;
      } else {
        indices.push_back(static_cast<HighsInt>(reducedcost.size()));
        reducedcost.push_back(step);
        upper.push_back(slackupper);
      }
    }

    double threshold = static_cast<double>(maxviolation + primal_feastol);

    indices.erase(std::remove_if(indices.begin(), indices.end(),
                                 [&](HighsInt i) {
                                   return static_cast<size_t>(i) >=
                                              positions.size() ||
                                          abs(reducedcost[i]) <= threshold;
                                 }),
                  indices.end());
    if (indices.empty()) continue;

    auto updateNonZeros = [&](HighsInt row, HighsCDouble& rhs,
                              HighsInt direction) {
      for (HighsInt i : indices) {
        assert(Arow[positions[i]] == row);
        HighsCDouble coefdelta = direction * (reducedcost[i] - maxviolation);
        HighsInt col = Acol[positions[i]];

        if (complementation[i] == -1) {
          rhs += coefdelta * model->col_lower_[col];
          addToMatrix(row, col, static_cast<double>(coefdelta));
        } else {
          rhs -= coefdelta * model->col_upper_[col];
          addToMatrix(row, col, static_cast<double>(-coefdelta));
        }
      }
    };

    // update / add non-zeros
    if (scale < 0) {
      HighsCDouble lhs = model->row_lower_[row];
      updateNonZeros(row, lhs, HighsInt{-1});
      model->row_lower_[row] = static_cast<double>(lhs);
    } else {
      HighsCDouble rhs = model->row_upper_[row];
      updateNonZeros(row, rhs, HighsInt{1});
      model->row_upper_[row] = static_cast<double>(rhs);
    }

    num_strengthened += indices.size();
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::detectImpliedIntegers() {
  for (HighsInt col = 0; col != model->num_col_; ++col)
    HPRESOLVE_CHECKED_CALL(static_cast<Result>(convertImpliedInteger(col)));
  return Result::kOk;
}

void HPresolve::ensureSdTplVetoIndex() {
  // Lazy build (first merge candidate OR first transformColumn): index the
  // ORIGINAL template forms (base + every link's expr/expr2) per original
  // column, and the multiplier columns per link.  The veto mirrors EXACTLY
  // the conditions remapSdTemplate's rescue paths verify (transformForm's
  // pair rewrite and the item-3 link merge), so veto and rescue always
  // agree.
  if (sdTplVetoBuilt) return;
  sdTplVetoBuilt = true;
  sdTplVetoActive = false;
  const HighsLp* orig = mipsolver ? mipsolver->orig_model_ : nullptr;
  if (orig != nullptr) {
    const HighsLp::HighsSdTemplate& t = orig->bilevel_.sd_template;
    // PROTECTION POLICY, a cost decision and not a gate: the veto forgoes
    // reductions and buys only remappability, so it is spent only where
    // the template's stored boxes already prove the block derivable
    // (sdTemplateCoveredOnStoredBoxes).  An unprotected template is still
    // installed, and still reaches the root whenever presolve happens to
    // leave it mappable (6 of the 45 such espresso templates got a root
    // block that way).
    if (t.aggregate_root && t.presolve_transform &&
        !t.links.empty() && sdTemplateCoveredOnStoredBoxes(t)) {
      sdTplVetoActive = true;
      HighsInt form = 0;
      auto addForm = [&](const std::vector<HighsInt>& idx,
                         const std::vector<double>& val) {
        for (size_t k = 0; k < idx.size(); ++k)
          if (val[k] != 0.0) sdTplCoef[idx[k]][form] += val[k];
        ++form;
      };
      addForm(t.base_index, t.base_value);
      for (size_t li = 0; li < t.links.size(); ++li) {
        addForm(t.links[li].expr_index, t.links[li].expr_value);
        addForm(t.links[li].expr2_index, t.links[li].expr2_value);
        sdTplUcolLink.emplace(t.links[li].u_col, (HighsInt)li);
      }
    }
  }
}

bool HPresolve::sdTemplateVetoesMerge(
    const HighsPostsolveStack& postsolve_stack, HighsInt col,
    HighsInt duplicateCol, double colScale) {
  ensureSdTplVetoIndex();
  if (!sdTplVetoActive) return false;
  const HighsInt oc = postsolve_stack.getOrigColIndex(col);
  const HighsInt od = postsolve_stack.getOrigColIndex(duplicateCol);
  auto ic = sdTplCoef.find(oc);
  auto id = sdTplCoef.find(od);
  const bool c_u = sdTplUcolLink.count(oc) > 0;
  const bool d_u = sdTplUcolLink.count(od) > 0;
  const bool c_sup = ic != sdTplCoef.end() || c_u;
  const bool d_sup = id != sdTplCoef.end() || d_u;
  if (!c_sup && !d_sup) return false;  // pair foreign to the template
  // CHAIN rule: the pairwise rewrite captures the merged variable's own
  // recovery at merge time; a SECOND merge on the surviving slot poisons
  // that capture (dup-chained-merge), and no pairwise identity rescues a
  // chain -- veto.
  if (sdTplMergedSurvivor.count(oc) || sdTplMergedSurvivor.count(od)) {
    return true;
  }
  // PRE-MERGE TRANSFORM rule (review finding C1): a member that a
  // transformColumn already scaled/shifted makes the pair unrescuable --
  // the rewrite's captured merged variable would live in transformed
  // space while the substitution uses original-space coefficients.
  // Mirrors the map builder's z_ok invalidation exactly.
  if (sdTplTransformedCol.count(oc) || sdTplTransformedCol.count(od)) {
    return true;
  }
  // FORM proportionality: every form containing either member must contain
  // both with  c_od == colScale * c_oc  (same relative tolerance as the
  // rewrite check; an absent member counts as coefficient 0 and fails
  // against a nonzero partner).
  {
    auto coefOf = [&](decltype(ic) it, HighsInt f) -> double {
      if (it == sdTplCoef.end()) return 0.0;
      auto fit = it->second.find(f);
      return fit == it->second.end() ? 0.0 : fit->second;
    };
    std::set<HighsInt> forms;
    if (ic != sdTplCoef.end())
      for (const auto& t : ic->second) forms.insert(t.first);
    if (id != sdTplCoef.end())
      for (const auto& t : id->second) forms.insert(t.first);
    for (HighsInt f : forms) {
      const double a = coefOf(ic, f);
      const double b = coefOf(id, f);
      const double ref =
          std::max({std::abs(b), std::abs(colScale * a), 1.0});
      if (std::abs(b - colScale * a) > 1e-9 * ref) {
        return true;
      }
    }
  }
  // MULTIPLIER columns: a lambda merged with a non-lambda is unrecoverable
  // (the pair rewrite works on forms, not on the multiplier slot); two
  // lambdas merge into one link only when the links' expr forms close the
  // item-3 algebra  C_od-link == colScale * C_oc-link.
  if (c_u != d_u) {
    return true;
  }
  if (c_u && d_u) {
    const HighsLp::HighsSdTemplate& t =
        mipsolver->orig_model_->bilevel_.sd_template;
    const HighsLp::HighsSdLink& lp_ = t.links[sdTplUcolLink[oc]];
    const HighsLp::HighsSdLink& lq_ = t.links[sdTplUcolLink[od]];
    std::map<HighsInt, double> r1, r2;
    for (size_t k = 0; k < lp_.expr_index.size(); ++k)
      r1[lp_.expr_index[k]] += lp_.expr_value[k];
    for (size_t k = 0; k < lq_.expr_index.size(); ++k)
      r2[lq_.expr_index[k]] += lq_.expr_value[k];
    bool prop = true;
    for (const auto& kv1 : r1) {
      const HighsInt c = kv1.first;
      const double a1 = kv1.second;
      auto it2 = r2.find(c);
      const double a2 = it2 == r2.end() ? 0.0 : it2->second;
      const double ref =
          std::max({std::abs(a2), std::abs(colScale * a1), 1.0});
      if (std::abs(a2 - colScale * a1) > 1e-9 * ref) {
        prop = false;
        break;
      }
    }
    if (prop)
      for (const auto& kv2 : r2) {
        const HighsInt c = kv2.first;
        const double a2 = kv2.second;
        if (r1.count(c)) continue;
        if (std::abs(a2) > 1e-9 * std::max(std::abs(a2), 1.0)) {
          prop = false;
          break;
        }
      }
    if (!prop) {
      return true;
    }
  }
  // Allowed: the rescue paths can handle it.  Remember the SURVIVOR so a
  // later chain-forming merge on this slot is vetoed.  (Conservative if the
  // postsolve record ends up not being pushed -- vetoing more is sound.)
  sdTplMergedSurvivor.insert(oc);
  return false;
}

HPresolve::Result HPresolve::detectParallelRowsAndCols(
    HighsPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.parallelRC);
  prcStats.start();
  assert(analysis_.allow_rule_[kPresolveRuleParallelRowsAndCols]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleParallelRowsAndCols);

  std::vector<std::uint64_t> rowHashes;
  std::vector<std::uint64_t> colHashes;
  std::vector<std::pair<double, HighsInt>> rowMax(rowsize.size());
  std::vector<std::pair<double, HighsInt>> colMax(colsize.size());

  HighsHashTable<HighsInt, HighsInt> numRowSingletons;

  HighsInt nnz = Avalue.size();
  rowHashes.assign(rowsize.begin(), rowsize.end());
  colHashes.assign(colsize.begin(), colsize.end());

  if (prcStats.enabled) prcStats.tAlloc = prcStats.now() - prcStats.t0;

  // Complementarity-pair member columns are pre-filtered out of the column
  // buckets below, so their colMax scale and their column hash are never read
  // and need not be built.  Hoist the "are there any pairs at all" test out of
  // the two per-nonzero loops; without complementarity this is a constant
  // false and the loops are unchanged.
  const bool haveComplCols = !colComplMember.empty();
  auto colHashDead = [&](HighsInt col) {
    return haveComplCols && colComplMember[col];
  };

  // Step 1: Determine scales for rows and columns and remove column singletons
  // from the initial row hashes which are initialized with the row sizes
  for (HighsInt i = 0; i != nnz; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(!colDeleted[Acol[i]]);
    if (colsize[Acol[i]] == 1) {
      colMax[Acol[i]].first = Avalue[i];
      --rowHashes[Arow[i]];
      numRowSingletons[Arow[i]] += 1;
      continue;
    }
    double absVal = std::abs(Avalue[i]);
    double absRowMax = std::abs(rowMax[Arow[i]].first);

    // among the largest values which are equal in tolerance
    // we use the nonzero with the smallest row/column index for the column/row
    // scale so that we ensure that duplicate rows/columns are scaled to have
    // the same sign
    if (absVal >= absRowMax - options->small_matrix_value) {
      // we are greater or equal with tolerances, check if we are either
      // strictly larger or equal with a smaller index and remember the signed
      // nonzero if one of those things is the case
      if (absVal > absRowMax + options->small_matrix_value ||
          Acol[i] < rowMax[Arow[i]].second) {
        rowMax[Arow[i]].first = Avalue[i];
        rowMax[Arow[i]].second = Acol[i];
      }
    }

    if (colHashDead(Acol[i])) continue;

    double absColMax = std::abs(colMax[Acol[i]].first);
    if (absVal >= absColMax - options->small_matrix_value) {
      if (absVal > absColMax + options->small_matrix_value ||
          Arow[i] < colMax[Acol[i]].second) {
        colMax[Acol[i]].first = Avalue[i];
        colMax[Acol[i]].second = Arow[i];
      }
    }
  }

  if (prcStats.enabled)
    prcStats.tPass1 = prcStats.now() - prcStats.t0 - prcStats.tAlloc;

  // Step 2: Compute hash values for rows and columns excluding singleton
  // columns.
  //
  // sparse_combine() spends a full modular exponentiation on deriving the
  // factor that belongs to the index it is given, ~15 modular multiplications,
  // and this loop calls it twice per nonzero -- which is where the hash build
  // spent nearly all of its time (0.67s of 0.71s per call on
  // neos-5114902-kasavu_50_50).  The factor depends on nothing but the index,
  // so derive it once per index into a grow-only cache and multiply with the
  // looked-up factor instead.  Bit for bit the same hashes; the whole matrix
  // scan drops from 2 * nnz exponentiations to max(numRow, numCol) of them,
  // and to none at all on the second and later calls.
  const double tPow0 = prcStats.enabled ? prcStats.now() : 0.0;
  const size_t numIndexPow =
      static_cast<size_t>(std::max(model->num_row_, model->num_col_));
  if (sparseIndexPow.size() < numIndexPow) {
    const size_t oldSize = sparseIndexPow.size();
    sparseIndexPow.resize(numIndexPow);
    for (size_t i = oldSize; i < numIndexPow; ++i)
      sparseIndexPow[i] = HighsHashHelpers::sparse_index_pow(
          static_cast<HighsInt>(i));
  }
  const std::uint64_t* indexPow = sparseIndexPow.data();
  if (prcStats.enabled) prcStats.tPow = prcStats.now() - tPow0;

  for (HighsInt i = 0; i != nnz; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(!rowDeleted[Arow[i]] && !colDeleted[Acol[i]]);
    if (colsize[Acol[i]] == 1) {
      colHashes[Acol[i]] = Arow[i];
    } else {
      // The row hash must see every non-singleton nonzero, including those in
      // member columns: only member COLUMNS are excluded from the buckets, the
      // rows they sit in are still candidates.
      HighsHashHelpers::sparse_combine_pow(
          rowHashes[Arow[i]], indexPow[Acol[i]],
          HighsHashHelpers::double_hash_code(Avalue[i] /
                                             rowMax[Arow[i]].first));
      // Same predicate as the colMax skip in step 1 -- it has to be, since
      // without that update colMax would still be zero here.
      if (colHashDead(Acol[i])) continue;
      HighsHashHelpers::sparse_combine_pow(
          colHashes[Acol[i]], indexPow[Arow[i]],
          HighsHashHelpers::double_hash_code(Avalue[i] /
                                             colMax[Acol[i]].first));
    }
  }

  // Step 3: Loop over the rows and columns and put them into buckets using the
  // computed hash values. Whenever a bucket already contains a row/column,
  // check if we can apply a (nearly) parallel row reduction or a
  // parallel/dominated column reduction.
  std::unordered_multimap<std::uint64_t, HighsInt> buckets;

  if (prcStats.enabled) {
    prcStats.tHash = prcStats.now() - prcStats.t0;
    prcStats.tPass2 =
        prcStats.tHash - prcStats.tAlloc - prcStats.tPass1 - prcStats.tPow;
    // Change witness: compare the freshly built hashes against those of the
    // previous call on this same object.  Not part of any timed region: the
    // origin is shifted by the time spent here.
    const double tw0 = prcStats.now();
    prcStats.delRowsCall = numDeletedRows;
    prcStats.delColsCall = numDeletedCols;
    for (HighsInt i = 0; i != nnz; ++i) {
      if (Avalue[i] == 0.0) continue;
      ++prcStats.nnzTotal;
      if (isComplRow(Arow[i])) ++prcStats.nnzComplRow;
      if (isComplMember(Acol[i])) ++prcStats.nnzMemberCol;
    }
    prcStats.haveWitness =
        prcStats.owner == static_cast<const void*>(this) &&
        prcStats.prevNumRow == model->num_row_ &&
        prcStats.prevNumCol == model->num_col_;
    if (prcStats.haveWitness) {
      for (HighsInt i = 0; i != model->num_row_; ++i) {
        if (rowDeleted[i]) continue;
        ++prcStats.rowsCmp;
        if (prcStats.prevRowHash[i] == rowHashes[i])
          ++prcStats.rowsSame;
        else
          prcStats.nnzChangedRows += rowsize[i];
      }
      for (HighsInt i = 0; i != model->num_col_; ++i) {
        if (colDeleted[i]) continue;
        ++prcStats.colsCmp;
        if (prcStats.prevColHash[i] == colHashes[i]) ++prcStats.colsSame;
      }
    }
    prcStats.owner = static_cast<const void*>(this);
    prcStats.prevNumRow = model->num_row_;
    prcStats.prevNumCol = model->num_col_;
    prcStats.prevRowHash = rowHashes;
    prcStats.prevColHash = colHashes;
    prcStats.t0 += prcStats.now() - tw0;
  }

  const bool debug_report = false;
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (colDeleted[i]) continue;
    if (colsize[i] == 0) {
      HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, i));
      continue;
    }
    if (prcStats.enabled) {
      ++prcStats.colsSeen;
      if (isComplMember(i)) ++prcStats.colMemberSkipped;
    }
    // A complementarity-pair member is refused by the guard inside the
    // candidate loop below no matter what it is paired with, so keep it out of
    // the buckets entirely -- as the row loop already does for
    // complementarity rows.  Every pair it could appear in, on either side,
    // ends at that guard, so no reduction changes; what goes away is one
    // hash-map insertion and one bucket scan per member column.  On KKT models
    // that is most of the column loop (1.08M of 1.50M live columns on
    // neos-5114902-kasavu_50_50).
    if (isComplMember(i)) continue;
    auto it = buckets.find(colHashes[i]);
    decltype(it) last = it;

    HighsInt delCol = -1;
    HighsInt parallelColCandidate = -2;
    int64_t bucketLen = 0;

    while (it != buckets.end() && it->first == colHashes[i]) {
      parallelColCandidate = it->second;
      last = it++;
      if (prcStats.enabled) {
        ++prcStats.colCands;
        ++bucketLen;
      }

      // we want to check if the columns are parallel, first rule out
      // hash collisions with different size columns
      if (colsize[i] != colsize[parallelColCandidate]) {
        if (prcStats.enabled) ++prcStats.colRefusedSize;
        continue;
      }
      // Skip if either column is a complementarity-pair member: merging would
      // eliminate one column and dominance fixing could remove its branchable
      // variable.  (Both sides are now pre-filtered above, so this is a
      // belt-and-braces check.)
      if (isComplMember(i) || isComplMember(parallelColCandidate)) {
        if (prcStats.enabled) ++prcStats.colRefusedMember;
        continue;
      }
      // The columns have the same length. Next we determine whether domination
      // is possible in one of the directions, and if it is we designate the
      // dominating column as column 2. The first thing we check is whether the
      // the objective value of one of the (scaled) columns is strictly better
      // then the objective value of the other column which rules out domination
      // in one direction.

      HighsInt col = -1;
      HighsInt duplicateCol = -1;
      double colScale;

      // helpers for checking dominance between parallel columns which is
      // possible for different cases of the variable types: if col can be
      // increased infinitely in which case duplicateCol can be fixed to its
      // lower bound. duplicateCol can be decreased infinitely in which case col
      // can be fixed to its upper bound. for both cases we exploit that the
      // column that remains unfixed can always compensate for the fixed column.
      // This only holds if the compensating column can compensate exactly for
      // feasible value of the fixed column. In the continuous case this
      // trivially holds. In the case where both variables are integer and the
      // scale is +- 1 this also holds trivially. If the scale is > 1 and both
      // variables are integer, this only holds in one direction. We can apply
      // the reduction due to the following reasoning: Applying the scale to
      // col, means we change its meaning and it is not an integer variable
      // anymore, but a variable that moves on multiples of 1/scale. As we have
      // taken care that the scale is >=1 and integral for two integer
      // variables, the scaled column can always exactly compensate for the
      // other column as it can move by 1/k with k being integer. Hence every
      // kth allowed value is integral and no integral value is skipped. If the
      // compensating column is integral
      bool checkColImplBounds = true;
      bool checkDuplicateColImplBounds = true;
      auto colUpperInf = [&]() {
        if (!checkColImplBounds) return false;
        if (mipsolver == nullptr) {
          // for LP we check strict redundancy of the bounds as otherwise dual
          // postsolve might fail when the bound is used in the optimal solution
          return colScale > 0 ? isUpperStrictlyImplied(col)
                              : isLowerStrictlyImplied(col);
        } else {
          // for MIP we do not need dual postsolve so the reduction is valid if
          // the bound is weakly redundant
          return colScale > 0 ? isUpperImplied(col) : isLowerImplied(col);
        }
      };

      auto colLowerInf = [&]() {
        if (!checkColImplBounds) return false;
        if (mipsolver == nullptr) {
          return colScale > 0 ? isLowerStrictlyImplied(col)
                              : isUpperStrictlyImplied(col);
        } else {
          return colScale > 0 ? isLowerImplied(col) : isUpperImplied(col);
        }
      };

      auto duplicateColUpperInf = [&]() {
        if (!checkDuplicateColImplBounds) return false;
        if (mipsolver == nullptr) {
          return isUpperStrictlyImplied(duplicateCol);
        } else {
          return isUpperImplied(duplicateCol);
        }
      };

      auto duplicateColLowerInf = [&]() {
        if (!checkDuplicateColImplBounds) return false;
        if (mipsolver == nullptr) {
          return isLowerStrictlyImplied(duplicateCol);
        } else {
          return isLowerImplied(duplicateCol);
        }
      };

      // Now check the if the variable types rule out domination in one
      // direction and already skip the column if that rules out domination in
      // both directions due to the previous check on the objective.
      if (model->integrality_[i] == HighsVarType::kInteger &&
          model->integrality_[parallelColCandidate] == HighsVarType::kInteger) {
        // both variables are integral, hence the scale must be integral
        // therefore first choose the smaller colMax value for col2, then check
        // integrality of colMax[col1] / colMax[col2].
        if (std::abs(colMax[i].first) <
            std::abs(colMax[parallelColCandidate].first)) {
          col = i;
          duplicateCol = parallelColCandidate;
        } else {
          col = parallelColCandidate;
          duplicateCol = i;
        }

        double scaleCand = colMax[duplicateCol].first / colMax[col].first;
        if (fractionality(scaleCand, &colScale) > options->small_matrix_value)
          continue;
        assert(std::abs(colScale) >= 1.0);

        // if the scale is larger than 1, duplicate column cannot compensate for
        // all values of scaled col due to integrality as the scaled column
        // moves on a grid of 1/scale.
        //
        // ToDo: Check whether this is too restrictive
        if (colScale != 1.0) checkDuplicateColImplBounds = false;
      } else if (model->integrality_[i] == HighsVarType::kInteger) {
        col = i;
        duplicateCol = parallelColCandidate;
        colScale = colMax[duplicateCol].first / colMax[col].first;

        // as col is integral and duplicateCol is not col cannot compensate for
        // duplicate col
        checkColImplBounds = false;
      } else {
        col = parallelColCandidate;
        duplicateCol = i;
        colScale = colMax[duplicateCol].first / colMax[col].first;

        // as col might be integral and duplicateCol is not integral. In that
        // case col cannot compensate for duplicate col
        checkColImplBounds =
            model->integrality_[parallelColCandidate] != HighsVarType::kInteger;
      }

      double objDiff = static_cast<double>(
          model->col_cost_[col] * static_cast<HighsCDouble>(colScale) -
          model->col_cost_[duplicateCol]);
      // if (std::abs(objDiff) > options->small_matrix_value) continue;
      constexpr HighsInt kMergeParallelCols = 0;
      constexpr HighsInt kDominanceColToUpper = 1;
      constexpr HighsInt kDominanceColToLower = 2;
      constexpr HighsInt kDominanceDuplicateColToUpper = 3;
      constexpr HighsInt kDominanceDuplicateColToLower = 4;

      HighsInt reductionCase = kMergeParallelCols;
      // now do the case distinctions for dominated columns
      // the cases are a lot simpler due to the helper functions
      // for checking the infinite bounds which automatically
      // incorporate the check for the variable types that allow domination.
      if (objDiff < -options->dual_feasibility_tolerance) {
        // scaled col is better than duplicate col
        if (colUpperInf() && model->col_lower_[duplicateCol] != -kHighsInf)
          reductionCase = kDominanceDuplicateColToLower;
        else if (duplicateColLowerInf() &&
                 (colScale < 0 || model->col_upper_[col] != kHighsInf) &&
                 (colScale > 0 || model->col_lower_[col] != -kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToUpper : kDominanceColToLower;
        else
          continue;
      } else if (objDiff > options->dual_feasibility_tolerance) {
        // duplicate col is better than scaled col
        if (colLowerInf() && model->col_upper_[duplicateCol] != kHighsInf)
          reductionCase = kDominanceDuplicateColToUpper;
        else if (duplicateColUpperInf() &&
                 (colScale < 0 || model->col_lower_[col] != -kHighsInf) &&
                 (colScale > 0 || model->col_upper_[col] != kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToLower : kDominanceColToUpper;
        else
          continue;
      } else {
        if (colUpperInf() && model->col_lower_[duplicateCol] != -kHighsInf)
          reductionCase = kDominanceDuplicateColToLower;
        else if (colLowerInf() && model->col_upper_[duplicateCol] != kHighsInf)
          reductionCase = kDominanceDuplicateColToUpper;
        else if (duplicateColUpperInf() &&
                 (colScale < 0 || model->col_lower_[col] != -kHighsInf) &&
                 (colScale > 0 || model->col_upper_[col] != kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToLower : kDominanceColToUpper;
        else if (duplicateColLowerInf() &&
                 (colScale < 0 || model->col_upper_[col] != kHighsInf) &&
                 (colScale > 0 || model->col_lower_[col] != -kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToUpper : kDominanceColToLower;
      }
      // The dominance cases keep only some optimal points; the capacity
      // guard (see capacityGuard()) keeps the merge only.
      if (reductionCase != kMergeParallelCols && capacityGuard()) continue;
      if (reductionCase == kMergeParallelCols) {
        const bool x_int = model->integrality_[col] == HighsVarType::kInteger;
        const bool y_int =
            model->integrality_[duplicateCol] == HighsVarType::kInteger;
        bool illegal_scale = true;
        if (x_int) {
          // The only possible reduction if the column parallelism check
          // succeeds is to merge the two columns into one. If one column is
          // integral this means we have restrictions on integers and need to
          // check additional conditions to allow the merging of two integer
          // columns, or a continuous column and an integer.
          if (model->integrality_[duplicateCol] != HighsVarType::kInteger) {
            assert(!y_int);
            // only one column is integral which cannot be duplicateCol due to
            // the way we assign the columns above
            //
            // Scale must not exceed 1/(y_u-y_l) in magnitude
            illegal_scale =
                std::abs(colScale * (model->col_upper_[duplicateCol] -
                                     model->col_lower_[duplicateCol])) <
                1.0 - primal_feastol;
            if (!illegal_scale && debug_report)
              printf(
                  "kMergeParallelCols: T-F is %s legal with scale %.4g and "
                  "duplicateCol = [%.4g, %.4g]\n",
                  illegal_scale ? "not" : "   ", colScale,
                  model->col_lower_[duplicateCol],
                  model->col_upper_[duplicateCol]);
          } else {
            // Both columns integer
            assert(x_int && y_int);
            // Scale must be integer and not exceed (x_u-x_l)+1 in magnitude
            const double scale_limit = model->col_upper_[col] -
                                       model->col_lower_[col] + 1 +
                                       primal_feastol;
            illegal_scale = std::fabs(colScale) > scale_limit;
          }
          if (illegal_scale) continue;
        } else {
          // Neither column integer: no problem with
          assert(!x_int && !y_int);
        }
      }

      bool parallel = true;
      if (prcStats.enabled) ++prcStats.colParallelChecks;
      // now check whether the coefficients are actually parallel
      for (const HighsSliceNonzero& colNz : getColumnVector(col)) {
        if (prcStats.enabled) ++prcStats.colFindNz;
        HighsInt duplicateColRowPos = findNonzero(colNz.index(), duplicateCol);
        parallel = duplicateColRowPos != -1;
        if (!parallel) break;

        parallel = std::abs(static_cast<double>(
                       Avalue[duplicateColRowPos] -
                       static_cast<HighsCDouble>(colScale) * colNz.value())) <=
                   options->small_matrix_value;
        if (!parallel) break;
      }

      if (!parallel) continue;

      // ParallelColAbsorb rounds its shift when both columns are integer.
      const bool bothIntegral =
          model->integrality_[col] == HighsVarType::kInteger &&
          model->integrality_[duplicateCol] == HighsVarType::kInteger;
      switch (reductionCase) {
        case kDominanceDuplicateColToLower:
          delCol = duplicateCol;
          if (colsize[duplicateCol] == 1) {
            HighsInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }
          // Forward map for original-space points (see ParallelColAbsorb):
          // a user solution with the dominated column off its fixed bound
          // otherwise maps to an infeasible presolved point.
          postsolve_stack.parallelColAbsorb(col, duplicateCol, colScale,
                                            model->col_lower_[duplicateCol],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, duplicateCol));
          break;
        case kDominanceDuplicateColToUpper:
          delCol = duplicateCol;
          if (colsize[duplicateCol] == 1) {
            HighsInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(col, duplicateCol, colScale,
                                            model->col_upper_[duplicateCol],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, duplicateCol));
          break;
        case kDominanceColToLower:
          delCol = col;
          if (colsize[col] == 1) {
            HighsInt row = Arow[colhead[col]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(duplicateCol, col, 1.0 / colScale,
                                            model->col_lower_[col],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
          break;
        case kDominanceColToUpper:
          delCol = col;
          if (colsize[col] == 1) {
            HighsInt row = Arow[colhead[col]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(duplicateCol, col, 1.0 / colScale,
                                            model->col_upper_[col],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
          break;
        case kMergeParallelCols:
          // Template-aware veto: skip exactly the merges remapSdTemplate's
          // rescue paths (pair rewrite / link merge) cannot undo -- see
          // sdTemplateVetoesMerge.  Skipping a reduction is always sound.
          if (sdTemplateVetoesMerge(postsolve_stack, col, duplicateCol,
                                    colScale))
            break;
          const bool ok_merge = postsolve_stack.duplicateColumn(
              colScale, model->col_lower_[col], model->col_upper_[col],
              model->col_lower_[duplicateCol], model->col_upper_[duplicateCol],
              col, duplicateCol,
              model->integrality_[col] == HighsVarType::kInteger,
              model->integrality_[duplicateCol] == HighsVarType::kInteger,
              options->mip_feasibility_tolerance);
          if (!ok_merge) {
            if (debug_report) {
              printf(
                  "HPresolve::detectParallelRowsAndCols Illegal merge "
                  "prevented\n");
            }
            continue;
          }
          // When merging a continuous variable into an integer
          // variable, the integer will become continuous - since any
          // value in its range can be mapped back to an integer and a
          // continuous variable. Hence the number of integer
          // variables in the rows corresponding to the former integer
          // variable reduces.
          //
          // With the opposite - merging an integer variable into a
          // continuous variable - the retained variable is
          // continuous, so no action is required
          bool rowsizeIntReduction =
              model->integrality_[duplicateCol] != HighsVarType::kInteger &&
              model->integrality_[col] == HighsVarType::kInteger;
          if (rowsizeIntReduction)
            model->integrality_[col] = HighsVarType::kContinuous;

          // markChangedCol stamps the C5 column channel itself, so the
          // integrality change above needs no separate complC5TouchCol.
          markChangedCol(col);
          if (colsize[duplicateCol] == 1) {
            HighsInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }

          // compute bounds of merged variable
          double mergeLower = 0;
          double mergeUpper = 0;
          if (colScale > 0) {
            mergeLower = model->col_lower_[col] +
                         colScale * model->col_lower_[duplicateCol];
            mergeUpper = model->col_upper_[col] +
                         colScale * model->col_upper_[duplicateCol];
          } else {
            mergeLower = model->col_lower_[col] +
                         colScale * model->col_upper_[duplicateCol];
            mergeUpper = model->col_upper_[col] +
                         colScale * model->col_lower_[duplicateCol];
          }

          // change bounds
          HPRESOLVE_CHECKED_CALL(changeColBounds(col, mergeLower, mergeUpper));

          // mark duplicate column as deleted
          markColDeleted(duplicateCol);
          // remove all nonzeros of duplicateCol
          for (HighsInt coliter = colhead[duplicateCol]; coliter != -1;) {
            assert(Acol[coliter] == duplicateCol);

            HighsInt colpos = coliter;
            HighsInt colrow = Arow[coliter];

            // if an integer column was merged into a continuous one make
            // sure to update the integral rowsize
            if (rowsizeIntReduction) rowsizeInteger[colrow] -= 1;

            coliter = Anext[coliter];

            unlink(colpos);

            reinsertEquation(colrow);
          }
          // set cost to zero
          model->col_cost_[duplicateCol] = 0;
          delCol = duplicateCol;

          // remove implied bounds, since they might in general not be valid
          // anymore
          resetColImpliedBounds(col);

          // if an implicit integer and an integer column were merged, check if
          // merged continuous column is implicit integer after merge
          if (rowsizeIntReduction && model->integrality_[duplicateCol] ==
                                         HighsVarType::kImplicitInteger) {
            StatusResult impliedInteger = isImpliedInteger(col);
            HPRESOLVE_CHECKED_CALL(static_cast<Result>(impliedInteger));
            if (impliedInteger) convertImpliedInteger(col, -1, true);
          }
          break;
      }

      break;
    }

    if (prcStats.enabled)
      prcStats.colBucketMax = std::max(prcStats.colBucketMax, bucketLen);

    if (delCol != -1) {
      if (prcStats.enabled) ++prcStats.colSuccess;
      if (delCol != i) buckets.erase(last);

      // we could have new row singletons since a column was removed. Remove
      // those rows immediately
      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    } else {
      buckets.emplace_hint(last, colHashes[i], i);
    }
  }

  buckets.clear();

  if (prcStats.enabled)
    prcStats.tCol = prcStats.now() - prcStats.t0 - prcStats.tHash;

  for (HighsInt i = 0; i != model->num_row_; ++i) {
    if (rowDeleted[i]) continue;
    // A complementarity row is branched on and must survive: keep it out of
    // the parallel-row buckets entirely, so it is neither merged into a
    // candidate nor used to modify one.  (A pair-aware merge of two exactly
    // parallel complementarity rows -- residuals coincide, so their duals
    // can be aggregated and one pair dropped -- would be a valid future
    // reduction, but requires merging the pairs as well.)
    if (isComplRow(i)) {
      if (prcStats.enabled) ++prcStats.rowMemberSkipped;
      continue;
    }
    if (rowsize[i] <= 1 || (rowsize[i] == 2 && isEquation(i))) {
      HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, i));
      continue;
    }
    auto getNumSingletons = [&](HighsInt row) {
      const HighsInt* numSingletonPtr = numRowSingletons.find(row);
      return (numSingletonPtr ? *numSingletonPtr : 0);
    };

    const HighsInt numSingleton = getNumSingletons(i);

    if (prcStats.enabled) {
      ++prcStats.rowsSeen;
      if (rowsize[i] - numSingleton == 0) ++prcStats.rowPureSingleton;
    }

    // A row whose nonzeros all sit in singleton columns can never take part in
    // a parallel-row reduction, so keep it out of the buckets entirely.
    // Proof, against the two guards below: the first requires the candidate to
    // have the same non-singleton size, i.e. also zero, so both rows have
    // numSingleton == rowsize >= 2 (rowsize <= 1 was handled above); the
    // second then hits the `numSingletonCandidate > 1 || numSingleton > 1`
    // branch, whose escape needs one of the two rows to have NO extra
    // singleton -- impossible here.  A candidate with a nonzero non-singleton
    // size is refused by the first guard.  So every pair involving such a row
    // is refused, and dropping them changes no reduction.
    //
    // This matters because these rows all hash to the same value: rowHashes is
    // seeded with rowsize and decremented once per singleton-column nonzero,
    // and only non-singleton nonzeros are mixed in, so a pure-singleton row
    // hashes to 0.  On KKT models they are numerous (25.9k on
    // neos-4722843-widden_50_50), and the resulting single bucket made the
    // scan quadratic: 336M candidate visits, 100% refused.
    if (rowsize[i] - numSingleton == 0) continue;

    auto it = buckets.find(rowHashes[i]);
    decltype(it) last = it;

#if !ENABLE_SPARSIFY_FOR_LP
    if (mipsolver == nullptr && options->lp_presolve_requires_basis_postsolve &&
        numSingleton != 0)
      continue;
#endif
    HighsInt delRow = -1;
    int64_t rowBucketLen = 0;
    if (it != buckets.end()) storeRow(i);
    while (it != buckets.end() && it->first == rowHashes[i]) {
      HighsInt parallelRowCand = it->second;
      last = it++;
      if (prcStats.enabled) {
        ++prcStats.rowCands;
        ++rowBucketLen;
      }

      // Capacity guard (see capacityGuard()): a restart presolve must not let
      // a cut row absorb or replace a model row, nor become an equation that
      // could then be added into a model row or make one dependent, because
      // the cut rows leave the model again at the end of the presolve.  The
      // surviving row of a pair is the candidate, so a cut-row candidate is
      // skipped; a cut row i may still tighten a model-row candidate.
      if (capacityGuard() && postsolve_stack.isCutRow(parallelRowCand))
        continue;

      // a candidate deleted since it entered the bucket is skipped
      if (rowDeleted[parallelRowCand]) continue;

      const HighsInt numSingletonCandidate = getNumSingletons(parallelRowCand);

#if !ENABLE_SPARSIFY_FOR_LP
      if (mipsolver == nullptr &&
          options->lp_presolve_requires_basis_postsolve &&
          numSingletonCandidate != 0) {
        if (prcStats.enabled) ++prcStats.rowRefusedLpBasis;
        continue;
      }
#endif
      if (rowsize[i] - numSingleton !=
          rowsize[parallelRowCand] - numSingletonCandidate) {
        if (prcStats.enabled) ++prcStats.rowRefusedSize;
        continue;
      }

      if (numSingletonCandidate > 1 || numSingleton > 1) {
        // we only handle the case where the rows have at most one extra
        // singleton except when one row has no extra singleton and is an
        // equation. In that case we sparsify the other row by adding the
        // equation and can subsequently solve it as an individual component as
        // it is a row which only contains singletons
        if ((numSingleton != 0 || !isEquation(i)) &&
            (numSingletonCandidate != 0 || !isEquation(parallelRowCand))) {
          if (prcStats.enabled) ++prcStats.rowRefusedSingletonRule;
          continue;
        }
      } else if (numSingletonCandidate != numSingleton) {
        // if only one of the two constraints has an extra singleton,
        // we require at least one of the constraints to be an equation
        // if that is the case we can add that equation to the other row
        // and will make it into either a row singleton or a doubleton equation
        // which is removed afterwards
        if (!isEquation(i) && !isEquation(parallelRowCand)) {
          if (prcStats.enabled) ++prcStats.rowRefusedSingletonRule;
          continue;
        }
      }

      double rowScale = rowMax[parallelRowCand].first / rowMax[i].first;
      // check parallel case
      bool parallel = true;
      if (prcStats.enabled) ++prcStats.rowParallelChecks;
      for (const HighsSliceNonzero& rowNz : getStoredRow()) {
        if (colsize[rowNz.index()] == 1)  // skip singletons
          continue;
        if (prcStats.enabled) ++prcStats.rowFindNz;
        HighsInt nzPos = findNonzero(parallelRowCand, rowNz.index());
        parallel = nzPos != -1;
        if (!parallel) break;

        parallel = std::abs(static_cast<double>(
                       Avalue[nzPos] -
                       static_cast<HighsCDouble>(rowScale) * rowNz.value())) <=
                   options->small_matrix_value;
        if (!parallel) break;
      }
      if (!parallel) continue;

      if (numSingleton == 0 && numSingletonCandidate == 0) {
        bool rowLowerTightened = false;
        bool rowUpperTightened = false;
        double newUpper;
        double newLower;
        if (rowScale > 0) {
          newUpper = model->row_upper_[i] * rowScale;
          newLower = model->row_lower_[i] * rowScale;
        } else {
          newLower = model->row_upper_[i] * rowScale;
          newUpper = model->row_lower_[i] * rowScale;
        }

        if (newUpper < model->row_upper_[parallelRowCand]) {
          if (newUpper < model->row_lower_[parallelRowCand] - primal_feastol)
            return Result::kPrimalInfeasible;

          if (newUpper < model->row_lower_[parallelRowCand])
            newUpper = model->row_lower_[parallelRowCand];

          if (newUpper < model->row_upper_[parallelRowCand]) {
            rowUpperTightened = true;
            if (rowScale > 0) {
              double tmp = rowDualLower[i] / rowScale;
              rowDualLower[i] = rowDualLower[parallelRowCand] * rowScale;
              rowDualLower[parallelRowCand] = tmp;
            } else {
              double tmp = rowDualUpper[i] / rowScale;
              rowDualUpper[i] = rowDualLower[parallelRowCand] * rowScale;
              rowDualLower[parallelRowCand] = tmp;
            }

            model->row_upper_[parallelRowCand] = newUpper;
          }
        }

        if (newLower > model->row_lower_[parallelRowCand]) {
          if (newLower > model->row_upper_[parallelRowCand] + primal_feastol)
            return Result::kPrimalInfeasible;

          if (newLower > model->row_upper_[parallelRowCand])
            newLower = model->row_upper_[parallelRowCand];

          if (newLower > model->row_lower_[parallelRowCand]) {
            // the rows lower bound is tightened
            // instead of updating the activities of dual constraints, we
            // can simply swap the bounds on the row duals. If the old
            // lower bound on the row dual was finite, the new row dual
            // lower bound is infinite as the new row lower bound must be
            // a finite value. This infinite contribution, was, however,
            // already counted from the parallel row. Therefore by
            // swapping the bounds unlinking the other row will not
            // decrease the infinity counter, but simply remove a bound
            // with zero contribution. For a negative scale we need to
            // swap with the negated upper bound of the row dual of row i.
            rowLowerTightened = true;
            if (rowScale > 0) {
              double tmp = rowDualUpper[i] / rowScale;
              rowDualUpper[i] = rowDualUpper[parallelRowCand] * rowScale;
              rowDualUpper[parallelRowCand] = tmp;
            } else {
              double tmp = rowDualLower[i] / rowScale;
              rowDualLower[i] = rowDualUpper[parallelRowCand] * rowScale;
              rowDualUpper[parallelRowCand] = tmp;
            }

            model->row_lower_[parallelRowCand] = newLower;
          }
        }
        // remove implied bounds, since they might in general not be valid
        // anymore
        resetRowDualImpliedBounds(parallelRowCand);

        postsolve_stack.duplicateRow(parallelRowCand, rowUpperTightened,
                                     rowLowerTightened, i, rowScale);
        delRow = i;
        markRowDeleted(i);
        for (HighsInt rowiter : rowpositions) unlink(rowiter);
        break;
      } else if (isEquation(i)) {
        // row i is equation and parallel (except for singletons)
        // add to the row parallelRowCand
        // printf(
        //    "nearly parallel case with %" HIGHSINT_FORMAT " singletons in eq
        //    row and %" HIGHSINT_FORMAT " " "singletons in other row(eq=%"
        //    HIGHSINT_FORMAT ")\n", numSingleton, numSingletonCandidate,
        //    model->row_lower_[parallelRowCand] ==
        //        model->row_upper_[parallelRowCand]);
        HPRESOLVE_CHECKED_CALL(equalityRowAddition(
            postsolve_stack, i, parallelRowCand, -rowScale, getStoredRow()));
        delRow = parallelRowCand;
        // the row presolve of the changed row can change row i and the
        // stored row positions, stop scanning
        break;
      } else if (isEquation(parallelRowCand)) {
        // printf(
        //    "nearly parallel case with %" HIGHSINT_FORMAT " singletons in eq
        //    row and %" HIGHSINT_FORMAT " " "singletons in other inequality
        //    row\n", numSingletonCandidate, numSingleton);
        // the row parallelRowCand is an equation; add it to the other row
        HPRESOLVE_CHECKED_CALL(equalityRowAddition(
            postsolve_stack, parallelRowCand, i,
            -rowMax[i].first / rowMax[parallelRowCand].first,
            getRowVector(parallelRowCand)));
        // row i has changed or has been deleted, stop scanning
        delRow = i;
        break;
      } else {
        assert(numSingleton == 1);
        assert(numSingletonCandidate == 1);

        double rowUpper;
        double rowLower;
        if (rowScale > 0) {
          rowUpper = model->row_upper_[i] * rowScale;
          rowLower = model->row_lower_[i] * rowScale;
        } else {
          rowLower = model->row_upper_[i] * rowScale;
          rowUpper = model->row_lower_[i] * rowScale;
        }
        // todo: two inequalities with one singleton. check whether the rows can
        // be converted to equations by introducing a shared slack variable
        // which is the case if the singletons have similar properties
        // (objective sign, bounds, scaled coefficient) and the scaled right
        // hand sides match. Then the case reduces to adding one equation to the
        // other and substituting one of the singletons due to the resulting
        // doubleton equation.
        //        printf("todo, two inequalities with one additional
        //        singleton\n");
        (void)rowLower;
        (void)rowUpper;
      }
    }

    if (prcStats.enabled && rowBucketLen > prcStats.rowBucketMax) {
      prcStats.rowBucketMax = rowBucketLen;
      prcStats.rowMaxBucketCore = rowsize[i] - numSingleton;
    }

    if (delRow != -1) {
      if (prcStats.enabled) ++prcStats.rowSuccess;
      if (delRow != i) buckets.erase(last);

      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
    } else
      buckets.emplace_hint(last, rowHashes[i], i);
  }

  if (prcStats.enabled) {
    prcStats.tRow = prcStats.now() - prcStats.t0 - prcStats.tHash -
                    prcStats.tCol;
    prcStats.delRowsCall = numDeletedRows - prcStats.delRowsCall;
    prcStats.delColsCall = numDeletedCols - prcStats.delColsCall;
    prcStats.report(model->num_col_, model->num_row_);
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on)
    analysis_.stopPresolveRuleLog(kPresolveRuleParallelRowsAndCols);

  return Result::kOk;
}

template <typename RowStorageFormat>
HPresolve::Result HPresolve::equalityRowAddition(
    HighsPostsolveStack& postsolve_stack, HighsInt stayrow, HighsInt removerow,
    double scale, const HighsMatrixSlice<RowStorageFormat>& rowvector) {
  // extract non-zero positions
  std::vector<HighsInt> stay_rowpositions;
  getRowPositions(stayrow, stay_rowpositions);

  // update postsolve information
  postsolve_stack.equalityRowAddition(removerow, stayrow, scale, rowvector);

  // iterate over non-zero positions instead of iterating over the
  // HighsMatrixSlice because the latter contains pointers to Acol and Avalue
  // that may be invalidated if these vectors are reallocated
  // (see std::vector::push_back performed in HPresolve::addToMatrix).
  for (HighsInt rowiter : stay_rowpositions) {
    HighsInt pos = findNonzero(removerow, Acol[rowiter]);
    if (pos != -1)
      unlink(pos);  // all common nonzeros are cancelled, as the rows are
                    // parallel
    else            // might introduce a singleton
      addToMatrix(removerow, Acol[rowiter], scale * Avalue[rowiter]);
  }

  if (model->row_upper_[removerow] != kHighsInf)
    model->row_upper_[removerow] = static_cast<double>(
        model->row_upper_[removerow] +
        static_cast<HighsCDouble>(scale) * model->row_upper_[stayrow]);
  if (model->row_lower_[removerow] != -kHighsInf)
    model->row_lower_[removerow] = static_cast<double>(
        model->row_lower_[removerow] +
        static_cast<HighsCDouble>(scale) * model->row_upper_[stayrow]);

  // the addition changes the size of removerow, so an equation must be
  // re-keyed in the size-ordered equation set; otherwise the next
  // removeDoubletonEquations finds a stale size
  reinsertEquation(removerow);

  // row is now a singleton row, doubleton equation, or a row
  // that contains only singletons and we let the normal row presolve
  // handle the cases
  HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, removerow));
  return Result::kOk;
}

void HPresolve::setRelaxedImpliedBounds() {
  double hugeBound = primal_feastol / kHighsTiny;
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (model->col_lower_[i] >= implColLower[i] &&
        model->col_upper_[i] <= implColUpper[i])
      continue;

    if (std::abs(implColLower[i]) <= hugeBound) {
      // if the bound is derived from a small nonzero value
      // then we want to increase the margin so that we make sure
      // the row it was derived from is violated if the column sits
      // at this relaxed bound in the final solution.
      HighsInt nzPos = findNonzero(colLowerSource[i], i);

      double boundRelax = std::max(1000.0, std::abs(implColLower[i])) *
                          primal_feastol /
                          std::min(1.0, std::abs(Avalue[nzPos]));

      double newLb = implColLower[i] - boundRelax;
      if (newLb > model->col_lower_[i] + boundRelax)
        model->col_lower_[i] = newLb;
    }

    if (std::abs(implColUpper[i]) <= hugeBound) {
      HighsInt nzPos = findNonzero(colUpperSource[i], i);

      double boundRelax = std::max(1000.0, std::abs(implColUpper[i])) *
                          primal_feastol /
                          std::min(1.0, std::abs(Avalue[nzPos]));

      double newUb = implColUpper[i] + boundRelax;
      if (newUb < model->col_upper_[i] - boundRelax)
        model->col_upper_[i] = newUb;
    }
  }
}

void HPresolve::extractVarBounds(HighsInt row) {
  // extract variable bound constraints from the row

  // return if row is empty or a singleton or contains no integer variables
  if (mipsolver == nullptr || rowsize[row] <= 1 || rowsizeInteger[row] == 0)
    return;

  // check if variable bounds can be derived from row
  HighsInt numInfSumLower = impliedRowBounds.getNumInfSumLower(row);
  HighsInt numInfSumUpper = impliedRowBounds.getNumInfSumUpper(row);
  bool useLhs = model->row_lower_[row] != -kHighsInf && numInfSumUpper <= 1;
  bool useRhs = model->row_upper_[row] != kHighsInf && numInfSumLower <= 1;
  if (!useLhs && !useRhs) return;

  // check if row contains a single binary variable
  HighsInt binCol = -1;
  double binCoef = 0.0;
  for (const auto& nonzero : getRowVector(row)) {
    // skip fixed variables
    if (model->col_lower_[nonzero.index()] ==
        model->col_upper_[nonzero.index()])
      continue;

    // find binary variable
    if (model->integrality_[nonzero.index()] == HighsVarType::kInteger &&
        model->col_lower_[nonzero.index()] == 0.0 &&
        model->col_upper_[nonzero.index()] == 1.0) {
      // return if there is more than one binary variable
      if (binCol != -1) return;
      binCol = nonzero.index();
      binCoef = nonzero.value();
    }
  }
  // return if there is no binary variable
  if (binCol == -1) return;

  for (const auto& nonzero : getRowVector(row)) {
    // skip fixed variables
    if (model->col_lower_[nonzero.index()] ==
        model->col_upper_[nonzero.index()])
      continue;

    // skip binary variable
    if (nonzero.index() == binCol) continue;

    // compute VLB constant
    double vlbConstant = -kHighsInf;
    if (useLhs) {
      double residual = impliedRowBounds.getResidualSumUpper(
          row, nonzero.index(), nonzero.value(), binCol, binCoef, 0.0);
      if (residual != kHighsInf) {
        vlbConstant = static_cast<double>(
            (static_cast<HighsCDouble>(model->row_lower_[row]) - residual) /
            std::abs(nonzero.value()));
        useLhs = numInfSumUpper == 0;
      }
    }

    // compute VUB constant
    double vubConstant = kHighsInf;
    if (useRhs) {
      double residual = impliedRowBounds.getResidualSumLower(
          row, nonzero.index(), nonzero.value(), binCol, binCoef, 0.0);
      if (residual != -kHighsInf) {
        vubConstant = static_cast<double>(
            (static_cast<HighsCDouble>(model->row_upper_[row]) - residual) /
            std::abs(nonzero.value()));
        useRhs = numInfSumLower == 0;
      }
    }

    // switch sign if continuous variable has a negative coefficient
    if (nonzero.value() < 0) {
      vlbConstant *= -1;
      vubConstant *= -1;
      std::swap(vlbConstant, vubConstant);
    }

    // compute coefficient for binary variable
    double vbCoef = -binCoef / nonzero.value();

    // add VLB
    if (vlbConstant != -kHighsInf)
      mipsolver->mipdata_->implications.addVLB(
          nonzero.index(), binCol, vbCoef, vlbConstant,
          model->col_lower_[nonzero.index()],
          model->integrality_[nonzero.index()] != HighsVarType::kContinuous);

    // add VUB
    if (vubConstant != kHighsInf)
      mipsolver->mipdata_->implications.addVUB(
          nonzero.index(), binCol, vbCoef, vubConstant,
          model->col_upper_[nonzero.index()],
          model->integrality_[nonzero.index()] != HighsVarType::kContinuous);

    // stop if no additional variable bounds can be found
    if (!useLhs && !useRhs) break;
  }
}

// Not currently called
void HPresolve::debug(const HighsLp& lp, const HighsOptions& options) {
  HighsSolution reducedsol;
  HighsBasis reducedbasis;

  HighsSolution sol;
  HighsBasis basis;

  HighsLp model = lp;
  model.integrality_.assign(lp.num_col_, HighsVarType::kContinuous);

  HighsPostsolveStack postsolve_stack;
  postsolve_stack.initializeIndexMaps(lp.num_row_, lp.num_col_);
  {
    HPresolve presolve;
    presolve.okSetInput(model, options, options.presolve_reduction_limit);
    // presolve.setReductionLimit(1622017);
    if (presolve.run(postsolve_stack) != HighsModelStatus::kNotset) return;
    Highs highs;
    highs.passModel(model);
    highs.passOptions(options);
    highs.setOptionValue("presolve", kHighsOffString);
    highs.run();
    if (highs.getModelStatus() != HighsModelStatus::kOptimal) return;
    reducedsol = highs.getSolution();
    reducedbasis = highs.getBasis();
  }
  model = lp;
  sol = reducedsol;
  basis = reducedbasis;
  postsolve_stack.undo(options, sol, basis);
  refineBasis(lp, sol, basis);
  calculateRowValuesQuad(model, sol);
#if 0
  Highs highs;
  highs.passModel(model);
  highs.passOptions(options);
  highs.setSolution(sol);
  basis.debug_origin_name = "HPresolve::debug";
  highs.setBasis(basis);
  highs.run();
  return;
#endif
  std::vector<HighsInt> flagCol(lp.num_col_, 1);
  std::vector<HighsInt> flagRow(lp.num_row_, 1);
  std::vector<HighsInt> Aend;
  std::vector<HighsInt> ARstart;
  std::vector<HighsInt> ARindex;
  std::vector<double> ARvalue;
  dev_kkt_check::KktInfo kktinfo = dev_kkt_check::initInfo();
  Aend.assign(model.a_matrix_.start_.begin() + 1, model.a_matrix_.start_.end());
  highsSparseTranspose(model.num_row_, model.num_col_, model.a_matrix_.start_,
                       model.a_matrix_.index_, model.a_matrix_.value_, ARstart,
                       ARindex, ARvalue);
  dev_kkt_check::State state(
      model.num_col_, model.num_row_, model.a_matrix_.start_, Aend,
      model.a_matrix_.index_, model.a_matrix_.value_, ARstart, ARindex, ARvalue,
      model.col_cost_, model.col_lower_, model.col_upper_, model.row_lower_,
      model.row_upper_, flagCol, flagRow, sol.col_value, sol.col_dual,
      sol.row_value, sol.row_dual, basis.col_status, basis.row_status);
  bool checkResult = dev_kkt_check::checkKkt(state, kktinfo);
  if (checkResult && kktinfo.pass_bfs) {
    printf("kkt check of postsolved solution and basis passed\n");
    return;
  }
  size_t good = postsolve_stack.numReductions();
  size_t bad = 0;
  size_t reductionLim = (good + bad) / 2;

  // good = 1734357, bad = 1734289;
  // good = 1050606, bad = 1050605;
  // good = 1811527, bad = 1811526;
  // reductionLim = bad;
  do {
    model = lp;
    model.integrality_.assign(lp.num_col_, HighsVarType::kContinuous);

    {
      HPresolve presolve;
      presolve.okSetInput(model, options, options.presolve_reduction_limit);
      presolve.computeIntermediateMatrix(flagRow, flagCol, reductionLim);
    }
#if 1
    model = lp;
    model.integrality_.assign(lp.num_col_, HighsVarType::kContinuous);
    HPresolve presolve;
    presolve.okSetInput(model, options, options.presolve_reduction_limit);
    HighsPostsolveStack tmp;
    tmp.initializeIndexMaps(model.num_row_, model.num_col_);
    presolve.setReductionLimit(reductionLim);
    presolve.run(tmp);

    sol = reducedsol;
    basis = reducedbasis;
    postsolve_stack.undoUntil(options, sol, basis, tmp.numReductions());

    HighsBasis temp_basis;
    HighsSolution temp_sol;
    temp_basis.col_status.resize(model.num_col_);
    temp_sol.col_dual.resize(model.num_col_);
    temp_sol.col_value.resize(model.num_col_);
    for (HighsInt i = 0; i != model.num_col_; ++i) {
      temp_sol.col_dual[i] = sol.col_dual[tmp.getOrigColIndex(i)];
      temp_sol.col_value[i] = sol.col_value[tmp.getOrigColIndex(i)];
      temp_basis.col_status[i] = basis.col_status[tmp.getOrigColIndex(i)];
    }

    temp_basis.row_status.resize(model.num_row_);
    temp_sol.row_dual.resize(model.num_row_);
    for (HighsInt i = 0; i != model.num_row_; ++i) {
      temp_sol.row_dual[i] = sol.row_dual[tmp.getOrigRowIndex(i)];
      temp_basis.row_status[i] = basis.row_status[tmp.getOrigRowIndex(i)];
    }
    temp_sol.row_value.resize(model.num_row_);
    calculateRowValuesQuad(model, sol);
    temp_basis.valid = true;
    temp_basis.useful = true;
    refineBasis(model, temp_sol, temp_basis);
    Highs highs;
    highs.passOptions(options);
    highs.passModel(model);
    temp_basis.debug_origin_name = "HPresolve::debug";
    highs.setBasis(temp_basis);
    // highs.writeModel("model.mps");
    // highs.writeBasis("bad.bas");
    highs.run();
    printf("simplex iterations with postsolved basis: %" HIGHSINT_FORMAT "\n",
           highs.getInfo().simplex_iteration_count);
    checkResult = highs.getInfo().simplex_iteration_count == 0;
#else

    if (reductionLim == good) break;

    Aend.assign(model.a_matrix_.start_.begin() + 1,
                model.a_matrix_.start_.end());
    highsSparseTranspose(model.num_row_, model.num_col_, model.a_matrix_.start_,
                         model.a_matrix_.index_, model.a_matrix_.value_,
                         ARstart, ARindex, ARvalue);
    sol = reducedsol;
    basis = reducedbasis;
    postsolve_stack.undoUntil(options, sol, basis, reductionLim);

    calculateRowValuesQuad(model, sol);
    kktinfo = dev_kkt_check::initInfo();
    checkResult = dev_kkt_check::checkKkt(state, kktinfo);
    checkResult = checkResult && kktinfo.pass_bfs;
#endif
    if (bad == good - 1) break;

    if (checkResult) {
      good = reductionLim;
    } else {
      bad = reductionLim;
    }
    reductionLim = (bad + good) / 2;
    printf("binary search ongoing: good=%zu, bad=%zu\n", good, bad);
  } while (true);

  printf("binary search finished: good=%zu, bad=%zu\n", good, bad);
  assert(false);
}

HPresolve::Result HPresolve::sparsify(HighsPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.sparsifyT);
  assert(analysis_.allow_rule_[kPresolveRuleSparsify]);
  std::vector<HighsPostsolveStack::Nonzero> sparsifyRows;
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleSparsify);
  HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
  HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
  EquationReadScope eqReadScope(*this);
  std::vector<HighsInt> tmpEquations;
  tmpEquations.reserve(equations.size());

  const double minNonzeroVal = std::sqrt(primal_feastol);

  for (const auto& eq : equations) tmpEquations.emplace_back(eq.second);
  for (HighsInt eqrow : tmpEquations) {
    if (rowDeleted[eqrow]) continue;

    assert(!rowDeleted[eqrow]);
    assert(isEquation(eqrow));

    storeRow(eqrow);

    HighsInt sparsestCol = -1;
    HighsInt secondSparsestCol = -1;
    HighsInt sparsestColLen = kHighsIInf;
    HighsInt secondSparsestColLen = kHighsIInf;
    for (HighsInt nzPos : rowpositions) {
      HighsInt col = Acol[nzPos];
      if (colsize[col] < sparsestColLen) {
        secondSparsestCol = sparsestCol;
        secondSparsestColLen = sparsestColLen;
        sparsestCol = col;
        sparsestColLen = colsize[col];
      } else if (colsize[col] < secondSparsestColLen) {
        secondSparsestCol = col;
        secondSparsestColLen = colsize[col];
      }
    }

    assert(sparsestCol != -1 && secondSparsestCol != -1);
    assert(colsize[sparsestCol] <= colsize[secondSparsestCol]);

    std::map<double, HighsInt> possibleScales;
    sparsifyRows.clear();

    for (const HighsSliceNonzero& colNz : getColumnVector(sparsestCol)) {
      HighsInt candRow = colNz.index();
      if (candRow == eqrow) continue;

      possibleScales.clear();

      HighsInt misses = 0;
      // allow no fillin if a completely continuous row is used to cancel a row
      // that has integers as there are instances where this leads to a huge
      // deterioration of cut performance
      HighsInt maxMisses = 1;
      if (rowsizeInteger[eqrow] == 0 && rowsizeInteger[candRow] != 0)
        --maxMisses;
      for (const HighsSliceNonzero& nonzero : getStoredRow()) {
        double candRowVal;
        if (nonzero.index() == sparsestCol) {
          candRowVal = colNz.value();
        } else {
          HighsInt nzPos = findNonzero(candRow, nonzero.index());
          if (nzPos == -1) {
            if (model->integrality_[nonzero.index()] ==
                    HighsVarType::kInteger &&
                model->col_upper_[nonzero.index()] -
                        model->col_lower_[nonzero.index()] >
                    1.5) {
              // do not allow fillin of general integers
              misses = 2;
              break;
            }
            ++misses;
            if (misses > maxMisses) break;
            continue;
          }
          candRowVal = Avalue[nzPos];
        }

        double scale = -candRowVal / nonzero.value();
        if (std::abs(scale) > 1e3) continue;

        double scaleTolerance = minNonzeroVal / std::abs(nonzero.value());
        auto it = possibleScales.lower_bound(scale - scaleTolerance);
        if (it != possibleScales.end() &&
            std::abs(it->first - scale) <= scaleTolerance) {
          // there already is a scale that is very close and could produce
          // a matrix value for this nonzero that is below the allowed
          // threshold. Therefore we check if the matrix value is small enough
          // for this nonzero to be deleted, in which case the number of
          // deleted nonzeros for the other scale is increased. If it is not
          // small enough we do not use this scale or the other one because
          // such small matrix values may lead to numerical troubles.

          // scale is already marked to be numerically bad
          if (it->second == -1) continue;

          if (std::abs(it->first * nonzero.value() + candRowVal) <=
              options->small_matrix_value)
            it->second += 1;
          else
            it->second = -1;
        } else
          possibleScales.emplace(scale, 1);
      }

      if (misses > maxMisses || possibleScales.empty()) continue;

      HighsInt numCancel = 0;
      double scale = 0.0;

      for (const auto& s : possibleScales) {
        if (s.second <= misses) continue;

        if (s.second > numCancel ||
            (s.second == numCancel && std::abs(s.first) < std::abs(scale))) {
          scale = s.first;
          numCancel = s.second;
        }
      }

      assert(scale != 0.0 || numCancel == 0);

      // cancels at least one nonzero if the scale cancels more than there is
      // fillin
      if (numCancel > misses) sparsifyRows.emplace_back(candRow, scale);
    }

    if (model->integrality_[sparsestCol] != HighsVarType::kInteger ||
        (model->col_upper_[sparsestCol] - model->col_lower_[sparsestCol]) <
            1.5) {
      // now check for rows which do not contain the sparsest column but all
      // other columns by scanning the second sparsest column
      for (const HighsSliceNonzero& colNz :
           getColumnVector(secondSparsestCol)) {
        HighsInt candRow = colNz.index();
        if (candRow == eqrow) continue;

        if (rowsizeInteger[eqrow] == 0 && rowsizeInteger[candRow] != 0)
          continue;

        HighsInt sparsestColPos = findNonzero(candRow, sparsestCol);

        // if the row has a nonzero for the sparsest column we have already
        // checked it
        if (sparsestColPos != -1) continue;

        possibleScales.clear();
        bool skip = false;
        for (const HighsSliceNonzero& nonzero : getStoredRow()) {
          double candRowVal;
          if (nonzero.index() == secondSparsestCol) {
            candRowVal = colNz.value();
          } else {
            HighsInt nzPos = findNonzero(candRow, nonzero.index());
            // we already have a miss for the sparsest column, so with another
            // one we want to skip the row
            skip = nzPos == -1;
            if (skip) break;

            candRowVal = Avalue[nzPos];
          }

          double scale = -candRowVal / nonzero.value();
          if (std::abs(scale) > 1e3) continue;

          double scaleTolerance = minNonzeroVal / std::abs(nonzero.value());
          auto it = possibleScales.lower_bound(scale - scaleTolerance);
          if (it != possibleScales.end() &&
              std::abs(it->first - scale) <= scaleTolerance) {
            // there already is a scale that is very close and could produce
            // a matrix value for this nonzero that is below the allowed
            // threshold. Therefore we check if the matrix value is small enough
            // for this nonzero to be deleted, in which case the number of
            // deleted nonzeros for the other scale is increased. If it is not
            // small enough we do not use this scale or the other one because
            // such small matrix values may lead to numerical troubles.

            // scale is already marked to be numerically bad
            if (it->second == -1) continue;

            if (std::abs(it->first * nonzero.value() + candRowVal) <=
                options->small_matrix_value) {
              it->second += 1;
            } else {
              // mark scale to be numerically bad
              it->second = -1;
              continue;
            }
          } else
            possibleScales.emplace(scale, 1);
        }

        if (skip || possibleScales.empty()) continue;

        HighsInt numCancel = 0;
        double scale = 0.0;

        for (const auto& s : possibleScales) {
          if (s.second <= 1) continue;
          if (s.second > numCancel ||
              (s.second == numCancel && std::abs(s.first) < std::abs(scale))) {
            scale = s.first;
            numCancel = s.second;
          }
        }

        assert(scale != 0.0 || numCancel == 0);

        // cancels at least one nonzero if the scale cancels more than there is
        // fillin
        if (numCancel > 1) sparsifyRows.emplace_back(candRow, scale);
      }
    }

    if (sparsifyRows.empty()) continue;

    postsolve_stack.equalityRowAdditions(eqrow, getStoredRow(), sparsifyRows);
    double rhs = model->row_lower_[eqrow];
    for (const auto& sparsifyRow : sparsifyRows) {
      HighsInt row = sparsifyRow.index;
      double scale = sparsifyRow.value;

      if (model->row_lower_[row] != -kHighsInf)
        model->row_lower_[row] += scale * rhs;

      if (model->row_upper_[row] != kHighsInf)
        model->row_upper_[row] += scale * rhs;

      for (HighsInt pos : rowpositions)
        addToMatrix(row, Acol[pos], scale * Avalue[pos]);

      reinsertEquation(row);
    }

    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
    HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSparsify);

  return Result::kOk;
}

bool HPresolve::zeroRowActivityFeasible() const {
  // Check that zero row activity is feasible - called when reduced model
  // has no columns to assess whether the HighsModelStatus returned is
  // kOptimal or kInfeasible (as was required for 2326)
  for (HighsInt iRow = 0; iRow < model->num_row_; iRow++)
    if (model->row_lower_[iRow] > primal_feastol ||
        model->row_upper_[iRow] < -primal_feastol)
      return false;
  return true;
}

HighsInt HPresolve::debugGetCheckCol() const {
  const std::string check_col_name = "";  // c37";
  HighsInt check_col = -1;
  if (check_col_name == "") return check_col;
  if (model->col_names_.size()) {
    if (model->col_hash_.name2index.size() !=
        static_cast<size_t>(model->num_col_))
      model->col_hash_.form(model->col_names_);
    auto search = model->col_hash_.name2index.find(check_col_name);
    if (search != model->col_hash_.name2index.end()) {
      check_col = search->second;
      assert(model->col_names_[check_col] == check_col_name);
    }
  }
  return check_col;
}

HighsInt HPresolve::debugGetCheckRow() const {
  const std::string check_row_name = "";  //"row_ekk_119";
  HighsInt check_row = -1;
  if (check_row_name == "") return check_row;
  if (model->row_names_.size()) {
    if (model->row_hash_.name2index.size() !=
        static_cast<size_t>(model->num_row_))
      model->row_hash_.form(model->row_names_);
    auto search = model->row_hash_.name2index.find(check_row_name);
    if (search != model->row_hash_.name2index.end()) {
      check_row = search->second;
      assert(model->row_names_[check_row] == check_row_name);
    }
  }
  return check_row;
}

}  // namespace presolve
