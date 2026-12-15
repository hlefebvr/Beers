/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/check/floor_hold.cpp
 * @brief Test helper, loaded with LD_PRELOAD: trips the free-memory floor at
 * a guessed-cutoff sub-MIP call's start and holds the call until the floor
 * has tripped, for check_floor_during_submip.py's entry case.
 *
 * The free-memory floor (bilevel_min_free_memory) stops a solve only while
 * the process holds at least 1 GB, and the asynchronous tree's workers read
 * it once per 0.25 s of solve time.  In the thread that prints a
 * guessed-cutoff call's start line ("[guessed-cutoff] start at work ..."),
 * the helper allocates and touches as many bytes as bring the resident set
 * to FLOOR_HOLD_MB (default 1200).  It then holds that thread until another
 * thread has read /proc/self/statm (the last file of a floor reading,
 * memory_probe::read) and has afterwards locked a mutex: in the worker loop
 * that reader then has latched the floor and set the tree's stop flag (the
 * stop comes before the worker leaves its loop, and leaving takes the tree's
 * mutex).  The call therefore starts with the stop set, whatever the speed
 * of the machine.  Without a reading within FLOOR_HOLD_WAIT seconds
 * (default 120) the thread goes on anyway.  The helper writes to
 * FLOOR_HOLD_REPORT "placed call rss_before_mb <x> rss_after_mb <y>", then
 * "latched" or "timeout", then the time it held the thread and the mutex
 * locks and floor readings of the other threads meanwhile.  It sees the line
 * through the formatted-output functions the library calls (printf and
 * fprintf, and their _FORTIFY_SOURCE forms), and the reading and the lock
 * through fopen and pthread_mutex_lock, all interposed.  Linux and glibc
 * only.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>
#include <sys/mman.h>
#include <unistd.h>

#include <atomic>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>

extern "C" int __vprintf_chk(int flag, const char* format, va_list ap);
extern "C" int __vfprintf_chk(FILE* stream, int flag, const char* format,
                              va_list ap);
// glibc's own names of the functions this helper interposes (the same
// implementations), so that the wrappers need no symbol lookup.
extern "C" int __pthread_mutex_lock(pthread_mutex_t* mutex);
extern "C" FILE* fopen64(const char* path, const char* mode);

namespace {

// kIdle -> kWaiting (ballast in place, calling thread held) -> kRead
// (another thread read statm) -> kLatched (that thread locked a mutex) ->
// kDone (calling thread resumed).
enum State { kIdle, kWaiting, kRead, kLatched, kDone };

bool at_call = false;
std::atomic<int> state{kIdle};
std::atomic<pthread_t> caller{};
std::atomic<pthread_t> reader{};
void* volatile ballast = nullptr;
FILE* report = nullptr;
// While the calling thread is held: mutex locks and floor readings
// (/proc/self/statm opens) of the other threads, for the report.
std::atomic<long> held_locks{0};
std::atomic<long> held_readings{0};

double residentMb() {
  long long size_pages = 0, rss_pages = 0;
  FILE* f = fopen64("/proc/self/statm", "r");
  if (!f) return 0.0;
  const int n = std::fscanf(f, "%lld %lld", &size_pages, &rss_pages);
  std::fclose(f);
  if (n != 2) return 0.0;
  return double(rss_pages) * double(sysconf(_SC_PAGESIZE)) / 1048576.0;
}

void note(const char* line) {
  if (!report) return;
  std::fputs(line, report);
  std::fflush(report);
}

double secondsSince(const timespec& t0) {
  timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return double(t.tv_sec - t0.tv_sec) + 1e-9 * double(t.tv_nsec - t0.tv_nsec);
}

// Allocates and touches the bytes that bring the resident set to
// FLOOR_HOLD_MB; returns the resident set before, in MB.
double placeBallast() {
  const char* mb_env = std::getenv("FLOOR_HOLD_MB");
  const double target_mb = mb_env ? std::atof(mb_env) : 1200.0;
  const double before_mb = residentMb();
  const double need_mb = target_mb - before_mb;
  if (need_mb <= 0.0) return before_mb;
  const size_t bytes = size_t(need_mb * 1048576.0);
  void* p = mmap(nullptr, bytes, PROT_READ | PROT_WRITE,
                 MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (p == MAP_FAILED) return before_mb;
  // Huge pages, where the kernel offers them, touch the block in a few
  // hundred faults instead of a few hundred thousand.
  madvise(p, bytes, MADV_HUGEPAGE);
  std::memset(p, 1, bytes);
  ballast = p;
  return before_mb;
}

// In the calling thread: put the ballast in place and hold the thread until
// another thread has tripped the floor.
void tripAndHold() {
  const double before_mb = placeBallast();
  char line[256];
  std::snprintf(line, sizeof(line),
                "placed call rss_before_mb %.0f rss_after_mb %.0f\n",
                before_mb, residentMb());
  note(line);
  state.store(kWaiting);
  const char* wait_env = std::getenv("FLOOR_HOLD_WAIT");
  const double wait_s = wait_env ? std::atof(wait_env) : 120.0;
  timespec t0;
  clock_gettime(CLOCK_MONOTONIC, &t0);
  for (;;) {
    const double held = secondsSince(t0);
    const bool latched = state.load() == kLatched;
    if (latched || held > wait_s) {
      std::snprintf(line, sizeof(line),
                    "%s\nheld %.3f s, other threads: %ld mutex locks, "
                    "%ld floor readings\n",
                    latched ? "latched" : "timeout", held, held_locks.load(),
                    held_readings.load());
      note(line);
      break;
    }
    usleep(1000);
  }
  state.store(kDone);
}

// A formatted line the library is about to print.
void seen(const char* format) {
  if (!at_call || format == nullptr || state.load() != kIdle) return;
  if (std::strncmp(format, "[guessed-cutoff] start at work ", 31) != 0)
    return;
  caller.store(pthread_self());
  tripAndHold();
}

__attribute__((constructor)) void start() {
  at_call = true;
  const char* path = std::getenv("FLOOR_HOLD_REPORT");
  if (path && *path) report = fopen64(path, "w");
}

}  // namespace

extern "C" {

FILE* fopen(const char* path, const char* mode) {
  const int s = state.load();
  if ((s == kWaiting || s == kRead) && path &&
      std::strcmp(path, "/proc/self/statm") == 0 &&
      !pthread_equal(caller.load(), pthread_self())) {
    held_readings.fetch_add(1);
    if (s == kWaiting) {
      reader.store(pthread_self());
      int expected = kWaiting;
      state.compare_exchange_strong(expected, kRead);
    }
  }
  return fopen64(path, mode);
}

int pthread_mutex_lock(pthread_mutex_t* mutex) {
  const int s = state.load(std::memory_order_relaxed);
  if ((s == kWaiting || s == kRead) &&
      !pthread_equal(caller.load(), pthread_self()))
    held_locks.fetch_add(1, std::memory_order_relaxed);
  if (s == kRead && pthread_equal(reader.load(), pthread_self())) {
    int expected = kRead;
    state.compare_exchange_strong(expected, kLatched);
  }
  return __pthread_mutex_lock(mutex);
}

int printf(const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = std::vprintf(format, ap);
  va_end(ap);
  seen(format);
  return n;
}

int __printf_chk(int flag, const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = __vprintf_chk(flag, format, ap);
  va_end(ap);
  seen(format);
  return n;
}

int fprintf(FILE* stream, const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = std::vfprintf(stream, format, ap);
  va_end(ap);
  seen(format);
  return n;
}

int __fprintf_chk(FILE* stream, int flag, const char* format, ...) {
  va_list ap;
  va_start(ap, format);
  const int n = __vfprintf_chk(stream, flag, format, ap);
  va_end(ap);
  seen(format);
  return n;
}

}  // extern "C"
