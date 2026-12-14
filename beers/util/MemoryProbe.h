/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/util/MemoryProbe.h
 * @brief Live memory readings for the MIP memory stop.
 *
 * Linux only; everywhere else the probe reports "unknown" (infinite
 * headroom) and the stop never fires.  A reading costs two or three small
 * /proc reads, so callers rate-limit it (see HighsMipSolverData::checkLimits).
 */
#ifndef BEERS_UTIL_MEMORY_PROBE_H_
#define BEERS_UTIL_MEMORY_PROBE_H_

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

#include "lp_data/HConst.h"

#if defined(__linux__)
#include <unistd.h>
#endif
#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

namespace beers {
namespace memory_probe {

constexpr double kBytesPerMb = 1048576.0;

struct Reading {
  double available_mb = kHighsInf;  // min(MemAvailable, cgroup headroom)
  double total_mb = kHighsInf;      // min(MemTotal, cgroup limit)
  double rss_mb = 0.0;              // this process
  bool valid = false;
};

#if defined(__linux__)
namespace detail {

inline bool readFirstLine(const std::string& path, std::string& line) {
  FILE* f = std::fopen(path.c_str(), "r");
  if (!f) return false;
  char buf[256];
  const bool ok = std::fgets(buf, sizeof(buf), f) != nullptr;
  std::fclose(f);
  if (!ok) return false;
  line = buf;
  return true;
}

// kB value of a "/proc/meminfo" key, or -1.
inline double meminfoKb(const char* key) {
  FILE* f = std::fopen("/proc/meminfo", "r");
  if (!f) return -1.0;
  char buf[256];
  const size_t n = std::strlen(key);
  double value = -1.0;
  while (std::fgets(buf, sizeof(buf), f)) {
    if (std::strncmp(buf, key, n) == 0 && buf[n] == ':') {
      value = std::strtod(buf + n + 1, nullptr);
      break;
    }
  }
  std::fclose(f);
  return value;
}

// The two files holding this process's cgroup memory limit and usage, either
// hierarchy.  Resolved once; empty strings when there is no cgroup memory
// controller to read.
struct CgroupFiles {
  std::string limit, usage;
  CgroupFiles() {
    FILE* f = std::fopen("/proc/self/cgroup", "r");
    if (!f) return;
    char buf[512];
    std::string v1_path, v2_path;
    while (std::fgets(buf, sizeof(buf), f)) {
      std::string line(buf);
      while (!line.empty() && (line.back() == '\n' || line.back() == '\r'))
        line.pop_back();
      const size_t a = line.find(':');
      const size_t b = a == std::string::npos ? a : line.find(':', a + 1);
      if (b == std::string::npos) continue;
      const std::string controllers = line.substr(a + 1, b - a - 1);
      const std::string path = line.substr(b + 1);
      if (controllers.empty())
        v2_path = path;
      else if (("," + controllers + ",").find(",memory,") != std::string::npos)
        v1_path = path;
    }
    std::fclose(f);
    std::string cand_limit, cand_usage;
    if (!v1_path.empty()) {
      const std::string base = "/sys/fs/cgroup/memory" + v1_path;
      cand_limit = base + "/memory.limit_in_bytes";
      cand_usage = base + "/memory.usage_in_bytes";
    } else if (!v2_path.empty()) {
      const std::string base = "/sys/fs/cgroup" + v2_path;
      cand_limit = base + "/memory.max";
      cand_usage = base + "/memory.current";
    }
    std::string probe;
    if (!cand_limit.empty() && readFirstLine(cand_limit, probe) &&
        readFirstLine(cand_usage, probe)) {
      limit = cand_limit;
      usage = cand_usage;
    }
  }
};

}  // namespace detail

inline Reading read() {
  static const detail::CgroupFiles cgroup;
  Reading r;
  const double avail_kb = detail::meminfoKb("MemAvailable");
  const double total_kb = detail::meminfoKb("MemTotal");
  if (avail_kb < 0.0 || total_kb < 0.0) return r;
  r.available_mb = avail_kb / 1024.0;
  r.total_mb = total_kb / 1024.0;
  if (!cgroup.limit.empty()) {
    std::string lim, use;
    if (detail::readFirstLine(cgroup.limit, lim) &&
        detail::readFirstLine(cgroup.usage, use)) {
      // "max" (v2) or a huge sentinel (v1) means no limit.
      char* end = nullptr;
      const double limit_b = std::strtod(lim.c_str(), &end);
      const bool limited = end != lim.c_str() && limit_b > 0.0 &&
                           limit_b < 4.0e18 &&
                           limit_b / kBytesPerMb < r.total_mb;
      if (limited) {
        const double usage_b = std::strtod(use.c_str(), nullptr);
        const double headroom = (limit_b - usage_b) / kBytesPerMb;
        if (headroom < r.available_mb) r.available_mb = headroom;
        r.total_mb = limit_b / kBytesPerMb;
      }
    }
  }
  std::string statm;
  if (detail::readFirstLine("/proc/self/statm", statm)) {
    long long size_pages = 0, rss_pages = 0;
    if (std::sscanf(statm.c_str(), "%lld %lld", &size_pages, &rss_pages) == 2)
      r.rss_mb = double(rss_pages) * double(sysconf(_SC_PAGESIZE)) / kBytesPerMb;
  }
  r.valid = true;
  return r;
}
#else
inline Reading read() { return Reading(); }
#endif

// The process's peak resident set in MB: VmHWM from /proc/self/status on
// Linux, else getrusage's ru_maxrss (KiB on Linux, bytes on macOS); -1 when
// neither is available.
inline double peakRssMb() {
#if defined(__linux__)
  if (FILE* f = std::fopen("/proc/self/status", "r")) {
    char buf[256];
    double kb = -1.0;
    while (std::fgets(buf, sizeof(buf), f)) {
      if (std::strncmp(buf, "VmHWM:", 6) == 0) {
        kb = std::strtod(buf + 6, nullptr);
        break;
      }
    }
    std::fclose(f);
    if (kb >= 0.0) return kb / 1024.0;
  }
#endif
#if defined(__unix__) || defined(__APPLE__)
  struct rusage ru;
  if (getrusage(RUSAGE_SELF, &ru) == 0) {
#if defined(__APPLE__)
    return double(ru.ru_maxrss) / kBytesPerMb;
#else
    return double(ru.ru_maxrss) / 1024.0;
#endif
  }
#endif
  return -1.0;
}

}  // namespace memory_probe
}  // namespace beers

#endif  // BEERS_UTIL_MEMORY_PROBE_H_
