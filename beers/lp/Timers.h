// Kernel cycle counters of Beers LP: runtime switch.
// Available under the MIT License; see LICENSE.
//
// The rdtsc reads behind Counters::cycles / extraCycles / primalCycles and
// the BasisFactor profiles cost a few percent of the LP wall, and no
// decision reads them.  They are off unless BEERS_LP_TIMERS is on at
// startup (the switch rule of Env) or a tool calls setTimers: the
// engine unit tests and the cleanup replay bench turn them on by default
// and read the same variable with the same rule, so BEERS_LP_TIMERS=0
// measures without them there too.  The
// factor's bench-only statistics (BasisFactor FtStats, CompactStats,
// EtaProfile) follow the same switch.
// -DBEERS_LP_CYCLE_TIMERS=0 still compiles them out.
#ifndef BEERS_LP_TIMERS_H_
#define BEERS_LP_TIMERS_H_

#include <atomic>
#include <cstdint>

#ifndef BEERS_LP_CYCLE_TIMERS
#define BEERS_LP_CYCLE_TIMERS 1
#endif

namespace beers { namespace lp {

// Process-wide switch, read on every counter tick from any engine thread:
// relaxed atomic, a plain load on x86.
extern std::atomic<bool> g_timers;
inline void setTimers(bool on) { g_timers.store(on, std::memory_order_relaxed); }
inline bool timersOn() { return g_timers.load(std::memory_order_relaxed); }

inline uint64_t readTsc() {
#if BEERS_LP_CYCLE_TIMERS && defined(__x86_64__)
  if (!timersOn()) return 0;
  uint32_t lo, hi;
  __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
  return (uint64_t(hi) << 32) | lo;
#else
  return 0;
#endif
}

}}  // namespace beers::lp

#endif
