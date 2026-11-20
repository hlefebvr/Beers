// Per-record solver options sidecar (.pinopt) for .pinwl workloads.
// Plain C++17, no HiGHS includes (the Beers LP tests read it; beers-lp-bench
// writes it from the trace replay).
//
// The .pinwl format does not carry the options a record was solved with;
// the objective cutoff (objective_bound) in particular decides whether a
// native record ends ObjectiveBound.  `beers-lp-bench --extract-options X.pinwl`
// replays the trace named in the .pinwl header and writes X.pinopt:
//   "PINOPT01", u32 version (1), u32 len + source string,
//   per record: i64 serial, f64 objective_bound, f64 primal_tol, f64 dual_tol,
//   i64 simplex_iteration_limit, u8 randvec_latched_off,
//   u32 changed-count, then per changed option: u32 len + name, u8 type
//   (0 bool, 1 int, 2 double, 3 string), value (i64 / i64 / f64 / string).
//   The first record lists every option; later records only those whose
//   value differs from the previous record.  Terminator: i64 -1.
#ifndef CHECK_BILEVEL_LP_RECORD_OPTIONS_H_
#define CHECK_BILEVEL_LP_RECORD_OPTIONS_H_

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace lpopt {

struct OptionValue {
  std::string name;
  uint8_t type = 0;  // 0 bool, 1 int, 2 double, 3 string
  int64_t i = 0;
  double d = 0;
  std::string s;
  bool operator==(const OptionValue& o) const {
    return name == o.name && type == o.type && i == o.i &&
           std::memcmp(&d, &o.d, sizeof d) == 0 && s == o.s;
  }
};

struct RecordOptions {
  int64_t serial = -1;
  double objective_bound = 0;
  double primal_tol = 0, dual_tol = 0;
  int64_t iteration_limit = 0;
  uint8_t randvec_latched_off = 0;
  std::vector<OptionValue> changed;
};

namespace detail {
inline void fail(const std::string& m) { throw std::runtime_error("lp_record_options: " + m); }
}  // namespace detail

class Writer {
 public:
  Writer(const std::string& path, const std::string& source) {
    f_ = std::fopen(path.c_str(), "wb");
    if (!f_) detail::fail("cannot open " + path);
    raw("PINOPT01", 8);
    u32(1);
    str(source);
  }
  ~Writer() {
    if (f_) std::fclose(f_);
  }
  void write(const RecordOptions& r) {
    i64(r.serial);
    f64(r.objective_bound);
    f64(r.primal_tol);
    f64(r.dual_tol);
    i64(r.iteration_limit);
    u8(r.randvec_latched_off);
    u32(uint32_t(r.changed.size()));
    for (const OptionValue& o : r.changed) {
      str(o.name);
      u8(o.type);
      if (o.type == 2) f64(o.d);
      else if (o.type == 3) str(o.s);
      else i64(o.i);
    }
  }
  void finish() {
    i64(-1);
    if (std::fflush(f_) != 0) detail::fail("flush failed");
  }

 private:
  void raw(const void* p, size_t n) {
    if (n && std::fwrite(p, 1, n, f_) != n) detail::fail("write failed");
  }
  void u8(uint8_t v) { raw(&v, 1); }
  void u32(uint32_t v) { raw(&v, 4); }
  void i64(int64_t v) { raw(&v, 8); }
  void f64(double v) { raw(&v, 8); }
  void str(const std::string& s) {
    u32(uint32_t(s.size()));
    raw(s.data(), s.size());
  }
  std::FILE* f_ = nullptr;
};

class Reader {
 public:
  explicit Reader(const std::string& path) {
    f_ = std::fopen(path.c_str(), "rb");
    if (!f_) return;
    char magic[8];
    raw(magic, 8);
    if (std::memcmp(magic, "PINOPT01", 8) != 0) detail::fail("bad magic");
    if (u32() != 1) detail::fail("bad version");
    source_ = str();
  }
  ~Reader() {
    if (f_) std::fclose(f_);
  }
  bool good() const { return f_ != nullptr; }
  const std::string& source() const { return source_; }
  // false at the terminator.
  bool next(RecordOptions& r) {
    r.serial = i64();
    if (r.serial < 0) return false;
    r.objective_bound = f64();
    r.primal_tol = f64();
    r.dual_tol = f64();
    r.iteration_limit = i64();
    r.randvec_latched_off = u8();
    r.changed.resize(u32());
    for (OptionValue& o : r.changed) {
      o.name = str();
      o.type = u8();
      o.i = 0;
      o.d = 0;
      o.s.clear();
      if (o.type == 2) o.d = f64();
      else if (o.type == 3) o.s = str();
      else o.i = i64();
    }
    return true;
  }
  // Convenience: all records' cutoffs indexed by serial.
  static std::vector<double> objectiveBounds(const std::string& path) {
    std::vector<double> out;
    Reader rd(path);
    if (!rd.good()) return out;
    RecordOptions r;
    while (rd.next(r)) {
      if (size_t(r.serial) >= out.size()) out.resize(size_t(r.serial) + 1, 1e300);
      out[size_t(r.serial)] = r.objective_bound;
    }
    return out;
  }

 private:
  void raw(void* p, size_t n) {
    if (n && std::fread(p, 1, n, f_) != n) detail::fail("truncated");
  }
  uint8_t u8() { uint8_t v; raw(&v, 1); return v; }
  uint32_t u32() { uint32_t v; raw(&v, 4); return v; }
  int64_t i64() { int64_t v; raw(&v, 8); return v; }
  double f64() { double v; raw(&v, 8); return v; }
  std::string str() {
    const uint32_t n = u32();
    std::string s(n, '\0');
    if (n) raw(&s[0], n);
    return s;
  }
  std::FILE* f_ = nullptr;
  std::string source_;
};

}  // namespace lpopt

#endif
