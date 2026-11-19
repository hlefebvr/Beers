// Minimal streaming reader of node-LP trace files (V10 layout of the former
// tuned-simplex node-LP trace) for the pinlp tests and benches.  It only
// needs the standard library and the neutral LpModel: epoch records carry
// the full model, other records bound deltas; any record may carry the input
// basis.  Options, results and timings are skipped.
#ifndef CHECK_BILEVEL_PIN_TRACE_READER_H_
#define CHECK_BILEVEL_PIN_TRACE_READER_H_

#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"

namespace pintrace {

struct Record {
  int64_t serial = -1;
  bool tree = false;
  bool epoch = false;
  bool hasBasis = false;
  // Statuses as stored (0 lower, 1 basic, 2 upper, 3 zero, 4 nonbasic).
  std::vector<uint8_t> colStatus, rowStatus;
};

class Reader {
 public:
  bool open(const std::string& path, std::string* error) {
    buffer_.resize(1 << 20);
    in_.rdbuf()->pubsetbuf(&buffer_[0], std::streamsize(buffer_.size()));
    in_.open(path, std::ios::binary);
    if (!in_) return fail(error, "cannot open " + path);
    try {
      const uint64_t magic = uint64_t(getInt());
      if (magic != UINT64_C(0x4842534e4c50543a))
        return fail(error, "unsupported trace version (need V10)");
      intWidth_ = int(getInt());
      if (getDouble() != 1.2345678901234567) return fail(error, "double encoding");
      // version, githash, 4 LP gates, 4 cutoff/rowmax gates, 6 persistence
      // gates, 2 dual row price, ar position + reserved.
      for (int s = 0; s < 2 + 4 + 4 + 6 + 2 + 2; ++s) skipString();
    } catch (const std::exception& e) {
      return fail(error, e.what());
    }
    return true;
  }

  // Next record; false at the end of the stream (or on error, see error()).
  bool next(Record& rec) {
    try {
      const int64_t serial = getInt();
      if (serial == -1) return false;
      rec.serial = serial;
      rec.tree = getInt() != 0;
      getInt();  // fast
      const int64_t reason = getInt();
      rec.epoch = reason != 0;
      if (rec.epoch) {
        readModel();
        skipMetadata();
      } else {
        readBounds(model_.col_lower, model_.col_upper);
        readBounds(model_.row_lower, model_.row_upper);
      }
      rec.hasBasis = false;
      if (getInt() != 0) {
        if (getInt() != 0) {
          rec.hasBasis = true;
          readStatuses(rec.colStatus);
          readStatuses(rec.rowStatus);
          skipDoubles();  // edge weights
          getInt();
          getInt();
        }
      }
      skipOptions();
      getDouble();  // remaining time
      getInt();     // randvec latch
      // Result: call status, model status, objective, iterations, 2 counts,
      // 4 infeasibility doubles, then 119 timing words (V10) and the footer.
      skipWords(2 + 1 + 1 + 2 + 4 + 119);
      if (getInt() != serial) throw std::runtime_error("record footer mismatch");
      return true;
    } catch (const std::exception& e) {
      error_ = e.what();
      return false;
    }
  }

  const LpModel& model() const { return model_; }
  const std::string& error() const { return error_; }

 private:
  static bool fail(std::string* error, const std::string& text) {
    if (error) *error = text;
    return false;
  }
  void read(void* p, size_t n) {
    in_.read(static_cast<char*>(p), std::streamsize(n));
    if (!in_) throw std::runtime_error("truncated trace");
  }
  int64_t getInt() {
    int64_t v;
    read(&v, 8);
    return v;
  }
  double getDouble() {
    double v;
    read(&v, 8);
    return v;
  }
  uint64_t getCount() {
    const int64_t n = getInt();
    if (n < 0 || n > 100000000) throw std::runtime_error("invalid length");
    return uint64_t(n);
  }
  void skipWords(uint64_t n) {
    in_.ignore(std::streamsize(8 * n));
    if (!in_) throw std::runtime_error("truncated trace");
  }
  void skipString() {
    const uint64_t n = getCount();
    in_.ignore(std::streamsize(n));
    if (!in_) throw std::runtime_error("truncated trace");
  }
  void skipDoubles() { skipWords(getCount()); }
  void getDoubles(std::vector<double>& v) {
    v.resize(getCount());
    if (!v.empty()) read(v.data(), 8 * v.size());
  }
  void getInts(std::vector<LpIndex>& v) {
    const uint64_t n = getCount();
    tmp_.resize(n);
    if (n) read(tmp_.data(), 8 * n);
    v.resize(n);
    for (uint64_t k = 0; k < n; ++k) v[k] = LpIndex(tmp_[k]);
  }
  void readStatuses(std::vector<uint8_t>& s) {
    const uint64_t n = getCount();
    tmp_.resize(n);
    if (n) read(tmp_.data(), 8 * n);
    s.resize(n);
    for (uint64_t k = 0; k < n; ++k) s[k] = uint8_t(tmp_[k]);
  }
  void readModel() {
    LpModel& lp = model_;
    lp.num_col = LpIndex(getCount());
    lp.num_row = LpIndex(getCount());
    lp.sense = getInt() == -1 ? LpSense::kMaximize : LpSense::kMinimize;
    lp.offset = getDouble();
    getDoubles(lp.col_cost);
    getDoubles(lp.col_lower);
    getDoubles(lp.col_upper);
    getDoubles(lp.row_lower);
    getDoubles(lp.row_upper);
    const int64_t format = getInt();
    std::vector<LpIndex> start, pend, index;
    getInts(start);
    getInts(pend);
    getInts(index);
    std::vector<double> value;
    getDoubles(value);
    if (format == 1) {  // column-wise
      lp.a_start = start;
      lp.a_index = index;
      lp.a_value = value;
      if (lp.a_start.size() != size_t(lp.num_col) + 1)
        throw std::runtime_error("bad column starts");
    } else if (format == 2) {  // row-wise: transpose
      const LpIndex n = lp.num_col, m = lp.num_row;
      lp.a_start.assign(size_t(n) + 1, 0);
      for (LpIndex j : index) ++lp.a_start[size_t(j) + 1];
      for (LpIndex j = 0; j < n; ++j) lp.a_start[size_t(j) + 1] += lp.a_start[size_t(j)];
      lp.a_index.resize(index.size());
      lp.a_value.resize(index.size());
      std::vector<LpIndex> next(lp.a_start.begin(), lp.a_start.end() - 1);
      for (LpIndex i = 0; i < m; ++i)
        for (LpIndex k = start[size_t(i)]; k < start[size_t(i) + 1]; ++k) {
          const LpIndex p = next[size_t(index[size_t(k)])]++;
          lp.a_index[size_t(p)] = i;
          lp.a_value[size_t(p)] = value[size_t(k)];
        }
    } else {
      throw std::runtime_error("unsupported matrix format");
    }
  }
  void skipMetadata() {
    skipWords(getCount());
    for (int g = 0; g < 2; ++g) skipWords(4 * getCount());
  }
  void readBounds(std::vector<double>& lower, std::vector<double>& upper) {
    const uint64_t n = getCount();
    for (uint64_t k = 0; k < n; ++k) {
      const int64_t i = getInt();
      if (i < 0 || uint64_t(i) >= lower.size()) throw std::runtime_error("bad bound index");
      lower[size_t(i)] = getDouble();
      upper[size_t(i)] = getDouble();
    }
  }
  void skipOptions() {
    const uint64_t n = getCount();
    for (uint64_t k = 0; k < n; ++k) {
      skipString();
      const int64_t type = getInt();
      if (type == 3)
        skipString();
      else
        skipWords(1);
    }
  }

  std::ifstream in_;
  std::vector<char> buffer_;
  std::vector<int64_t> tmp_;
  LpModel model_;
  std::string error_;
  int intWidth_ = 4;
};

// Basic-variable header from statuses (variables j < n, logicals n + i);
// empty when the basis does not have exactly num_row basic variables.
inline std::vector<int32_t> basisHeader(const Record& rec, LpIndex n, LpIndex m) {
  std::vector<int32_t> head;
  if (rec.colStatus.size() != size_t(n) || rec.rowStatus.size() != size_t(m)) return head;
  for (LpIndex j = 0; j < n; ++j)
    if (rec.colStatus[size_t(j)] == 1) head.push_back(j);
  for (LpIndex i = 0; i < m; ++i)
    if (rec.rowStatus[size_t(i)] == 1) head.push_back(n + i);
  if (head.size() != size_t(m)) head.clear();
  return head;
}

}  // namespace pintrace

#endif
