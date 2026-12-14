/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/ProbeSideThread.h
 * @brief The guard of the parallel root probe's side workers.  It is in the
 * global namespace: the vendored HighsCliqueTable.cpp calls it.
 */
#ifndef BEERS_MIP_PROBE_SIDE_THREAD_H_
#define BEERS_MIP_PROBE_SIDE_THREAD_H_

#include <cstdint>

// Guard for the parallel root probe's side workers (issue #125).  A side
// worker runs probePass on its own std::thread beside the main thread; it
// must not touch shared MIP state (clique table, live global domain,
// incumbent, shared profiler).  ProbeSideThreadScope marks the thread for
// the worker's lifetime; probeSideThreadNote() at the shared-state entry
// points counts every access made on such a thread (Release) and asserts
// (Debug).  The parallel pass prints the count under BEERS_PROBE_TRACE.
extern thread_local bool tl_probe_side_thread;
void probeSideThreadHit(const char* what);
inline void probeSideThreadNote(const char* what) {
  if (tl_probe_side_thread) probeSideThreadHit(what);
}
// Process-wide count of probeSideThreadHit calls (monotone; callers diff it).
int64_t probeSideThreadHits();
struct ProbeSideThreadScope {
  ProbeSideThreadScope() { tl_probe_side_thread = true; }
  ~ProbeSideThreadScope() { tl_probe_side_thread = false; }
};

#endif  // BEERS_MIP_PROBE_SIDE_THREAD_H_
