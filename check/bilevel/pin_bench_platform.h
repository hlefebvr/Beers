// Platform shims for the pin benchmark / replay tools (check/bilevel).
// Available under the MIT License; see LICENSE.
//
// CPU affinity is Linux-only (sched_setaffinity); elsewhere the requests are
// no-ops and the tools say so.  cycleCounter() reads the x86-64 TSC, the
// AArch64 virtual counter (CNTVCT_EL0) or, on any other target, a
// steady_clock nanosecond count; callers calibrate it against steady_clock,
// so only its monotonicity matters.
#ifndef CHECK_BILEVEL_PIN_BENCH_PLATFORM_H_
#define CHECK_BILEVEL_PIN_BENCH_PLATFORM_H_

#include <chrono>
#include <cstdint>

#if defined(__linux__)
#include <sched.h>
#endif

namespace pinbench {

// True when this build can pin the process to one CPU.
inline bool affinitySupported() {
#if defined(__linux__)
  return true;
#else
  return false;
#endif
}

// The lowest CPU of the current affinity mask, -1 if unknown/unsupported.
inline int firstAllowedCpu() {
#if defined(__linux__)
  cpu_set_t set;
  CPU_ZERO(&set);
  if (sched_getaffinity(0, sizeof set, &set) == 0)
    for (int c = 0; c < CPU_SETSIZE; ++c)
      if (CPU_ISSET(c, &set)) return c;
#endif
  return -1;
}

// Pin the calling process to `cpu`; false when unsupported or refused.
inline bool pinToCpu(int cpu) {
#if defined(__linux__)
  if (cpu < 0) return false;
  cpu_set_t set;
  CPU_ZERO(&set);
  CPU_SET(cpu, &set);
  return sched_setaffinity(0, sizeof set, &set) == 0;
#else
  (void)cpu;
  return false;
#endif
}

inline uint64_t cycleCounter() {
#if defined(__x86_64__) || defined(__i386__)
  unsigned lo, hi;
  __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
  return (uint64_t(hi) << 32) | lo;
#elif defined(__aarch64__)
  uint64_t v;
  __asm__ __volatile__("mrs %0, cntvct_el0" : "=r"(v));
  return v;
#else
  return uint64_t(std::chrono::duration_cast<std::chrono::nanoseconds>(
                      std::chrono::steady_clock::now().time_since_epoch())
                      .count());
#endif
}

}  // namespace pinbench

#endif
