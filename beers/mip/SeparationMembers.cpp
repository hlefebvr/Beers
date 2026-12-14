/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsSeparation written for Beers, and the node-depth
// statistics of beers/mip/SeparationHelpers.h.  The forked
// beers/forked/mip/HighsSeparation.cpp keeps the upstream members.
#include <algorithm>
#include <cstdio>
#include <cstdlib>

#include "beers/mip/SeparationHelpers.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsSeparation.h"

HighsSeparation::~HighsSeparation() { flushCutStats(); }

void HighsSeparation::flushCutStats() {
  // mipdata_ is reached through the (const) mip solver reference: the
  // unique_ptr does not propagate const, and the totals are shared state
  // guarded by their own mutex.
  HighsMipSolverData* mipdata = mipworker_.getMipSolver().mipdata_.get();
  if (mipdata == nullptr) return;
  std::lock_guard<std::mutex> guard(mipdata->counters_.sepa_cut_totals_mutex);
  for (const std::unique_ptr<HighsSeparator>& sep : separators) {
    auto& total = mipdata->counters_.sepa_cut_totals[sep->getName()];
    total.first += sep->getNumCutsFound();
    total.second += sep->getNumCalls();
    // Sub-family split, for separators that mix cut families (see
    // HighsSeparator::cutBreakdown).
    for (const auto& sub : sep->cutBreakdown())
      mipdata->counters_.sepa_cut_breakdown[sep->getName()][sub.first] += sub.second;
    sep->resetStats();
  }
}

namespace beers {
namespace mip {

const char* const kDepthBucketName[13] = {
    "0",      "1",       "2-3",     "4-7",     "8-15",    "16-31", "32-63",
    "64-127", "128-255", "256-511", "512-1k",  "1k-2k",   "2k+"};

DepthStat::~DepthStat() {
  if (!enabled) return;
  long tr = 0, ti = 0;
  for (int i = 0; i < 13; ++i) {
    tr += rounds[i].load();
    ti += improving[i].load();
  }
  std::fprintf(stderr,
               "[depthstat-round] node sepa rounds %ld, bound-improving %ld "
               "(%.1f%%), maxdepth %ld\n",
               tr, ti, tr ? 100.0 * ti / tr : 0.0, maxdepth.load());
  const long c = calls.load();
  std::fprintf(stderr,
               "[depthstat-loop] separate() calls %ld, loop rounds %ld "
               "(%.3f/call), multi-round calls %ld (%.1f%%)\n",
               c, looprounds.load(), c ? double(looprounds.load()) / c : 0.0,
               multi.load(), c ? 100.0 * multi.load() / c : 0.0);
  for (int i = 0; i < 13; ++i) {
    const long r = rounds[i].load();
    if (!r) continue;
    std::fprintf(stderr,
                 "[depthstat-round]   d=%-8s rounds %8ld (%5.1f%%) improving "
                 "%8ld (%5.1f%%)\n",
                 kDepthBucketName[i], r, 100.0 * r / std::max(1L, tr),
                 improving[i].load(), 100.0 * improving[i].load() / r);
  }
}

DepthStat dstat;

}  // namespace mip
}  // namespace beers
