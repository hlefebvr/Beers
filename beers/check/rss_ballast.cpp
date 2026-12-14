/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/check/rss_ballast.cpp
 * @brief Test helper, loaded with LD_PRELOAD: raises the resident set of
 * the process it is loaded into when a trigger file appears.
 *
 * With RSS_BALLAST_TRIGGER=<path> in the environment, a thread polls for
 * <path> every 5 ms; once it exists, the thread allocates and touches as
 * many bytes as bring the process's resident set to RSS_BALLAST_MB
 * (default 1200) and holds them until the process exits.  The free-memory
 * floor (bilevel_min_free_memory) stops a solve only while the process holds at
 * least 1 GB, so check_floor_during_submip.py uses this to make the floor
 * trip at a moment of its choice.  With RSS_BALLAST_DONE=<path>, the thread
 * then writes the CLOCK_MONOTONIC time, in seconds, at which the block was
 * touched to <path> (the clock Python's time.monotonic reads on Linux), so
 * the script can time the stop from the moment the floor could trip.
 * Linux only.
 */
#include <pthread.h>
#include <sys/mman.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>

namespace {

void* volatile ballast = nullptr;

double residentMb() {
  long long size_pages = 0, rss_pages = 0;
  FILE* f = std::fopen("/proc/self/statm", "r");
  if (!f) return 0.0;
  const int n = std::fscanf(f, "%lld %lld", &size_pages, &rss_pages);
  std::fclose(f);
  if (n != 2) return 0.0;
  return double(rss_pages) * double(sysconf(_SC_PAGESIZE)) / 1048576.0;
}

void* watch(void* arg) {
  const char* trigger = static_cast<const char*>(arg);
  while (access(trigger, F_OK) != 0) usleep(5000);
  const char* mb_env = std::getenv("RSS_BALLAST_MB");
  const double target_mb = mb_env ? std::atof(mb_env) : 1200.0;
  const double need_mb = target_mb - residentMb();
  if (need_mb <= 0.0) return nullptr;
  const size_t bytes = size_t(need_mb * 1048576.0);
  void* p = mmap(nullptr, bytes, PROT_READ | PROT_WRITE,
                 MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (p == MAP_FAILED) return nullptr;
  // Huge pages, where the kernel offers them, touch the block in a few
  // hundred faults instead of a few hundred thousand.
  madvise(p, bytes, MADV_HUGEPAGE);
  std::memset(p, 1, bytes);
  ballast = p;
  const char* done = std::getenv("RSS_BALLAST_DONE");
  if (done && *done) {
    timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    // Written to a temporary name and renamed, so a reader sees all of it.
    char tmp[4096];
    std::snprintf(tmp, sizeof(tmp), "%s.tmp", done);
    if (FILE* f = std::fopen(tmp, "w")) {
      std::fprintf(f, "%.6f\n", double(ts.tv_sec) + 1e-9 * double(ts.tv_nsec));
      std::fclose(f);
      std::rename(tmp, done);
    }
  }
  return nullptr;
}

__attribute__((constructor)) void start() {
  const char* trigger = std::getenv("RSS_BALLAST_TRIGGER");
  if (!trigger || !*trigger) return;
  pthread_t t;
  if (pthread_create(&t, nullptr, watch, const_cast<char*>(trigger)) == 0)
    pthread_detach(t);
}

}  // namespace
