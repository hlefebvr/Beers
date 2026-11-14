// Kernel cycle counters of pinlp: runtime switch.
// Available under the MIT License; see LICENSE.
//
// The rdtsc reads behind Counters::cycles / extraCycles / primalCycles and
// the BasisFactor profiles cost a few percent of the LP wall, and no
// decision reads them.  They are off unless the environment sets
// HBS_PIN_TIMERS at startup or a tool calls
// setPinTimers(true) (the replay benches and the unit tests do).  The
// factor's bench-only statistics (BasisFactor FtStats, CompactStats,
// EtaProfile) follow the same switch.
// -DPINLP_TIMERS=0 still compiles them out.
#ifndef LP_IFACE_PIN_PIN_TIMERS_H_
#define LP_IFACE_PIN_PIN_TIMERS_H_

#include <atomic>
#include <cstdint>

#ifndef PINLP_TIMERS
#define PINLP_TIMERS 1
#endif

namespace pinlp {

// Process-wide switch, read on every counter tick from any engine thread:
// relaxed atomic, a plain load on x86.
extern std::atomic<bool> g_pinTimers;
inline void setPinTimers(bool on) { g_pinTimers.store(on, std::memory_order_relaxed); }
inline bool pinTimers() { return g_pinTimers.load(std::memory_order_relaxed); }

inline uint64_t pinTsc() {
#if PINLP_TIMERS && defined(__x86_64__)
  if (!pinTimers()) return 0;
  uint32_t lo, hi;
  __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
  return (uint64_t(hi) << 32) | lo;
#else
  return 0;
#endif
}

}  // namespace pinlp

#endif
