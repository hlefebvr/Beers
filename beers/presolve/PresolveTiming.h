/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/presolve/PresolveTiming.h
 * @brief The BEERS_PRESOLVE_TIMING accounting that the forked presolve and
 * the complementarity presolve share: phase clocks with their yield, the
 * per-thread counters and the timing scopes.
 */
#ifndef BEERS_PRESOLVE_PRESOLVE_TIMING_H_
#define BEERS_PRESOLVE_PRESOLVE_TIMING_H_

#include <chrono>
#include <cstdint>
#include <cstdio>

namespace presolve {

// Env-gated (BEERS_PRESOLVE_TIMING) wall-clock breakdown of the
// complementarity presolve components, accumulated across presolve rounds
// and reported to stderr at the end of each HPresolve::presolve call.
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

// Read once at load time (defined in beers/presolve/ComplementarityPresolve.cpp).
extern const bool complTimingEnabled;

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

// One set of counters per thread (defined in
// beers/presolve/ComplementarityPresolve.cpp).
extern thread_local ComplPresolveTiming complTiming;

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

}  // namespace presolve

#endif  // BEERS_PRESOLVE_PRESOLVE_TIMING_H_
