// Dependency-free reader/writer for the "pin workload" stream (.pinwl) that
// `pin-trace-bases` produces from a node-LP trace. Plain C++17, no HiGHS
// includes: the pin/ kernel tests and benches include this header directly.
// Format specification: workload-format.md in the campaign reports directory
// (field-by-field), summarized next to each routine below.
//
// All multi-byte values are little-endian. The reader/writer assume an IEEE
// double and a little-endian host, and refuse to build otherwise.
#ifndef CHECK_BILEVEL_PIN_WORKLOAD_H_
#define CHECK_BILEVEL_PIN_WORKLOAD_H_

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pinwl {

static_assert(sizeof(double) == 8, "IEEE double required");

constexpr char kMagic[8] = {'P', 'I', 'N', 'W', 'L', 'D', '0', '1'};
constexpr uint32_t kVersion = 1;

// Basis status byte values (same numbers as the HiGHS status enum, but this
// header does not depend on it).
enum Status : uint8_t { kLower = 0, kBasic = 1, kUpper = 2, kZero = 3, kNonbasic = 4 };

enum Kind : uint8_t { kTreeWarm = 0, kTreeRestore = 1, kTreeAnchor = 2, kResidentAuxiliary = 3 };
inline const char* kindName(int k) {
  static const char* const names[] = {"tree_warm", "tree_restore", "tree_anchor", "resident_auxiliary"};
  return k >= 0 && k < 4 ? names[k] : "unknown";
}

// How the incoming basis is encoded in the file.
enum IncomingMode : uint8_t {
  kIncomingNone = 0,          // native solver had no valid basis
  kIncomingPrevOptimal = 1,   // equals the previous record's optimal basis
  kIncomingReinstalled = 2,   // equals the basis reinstalled in this record
  kIncomingExplicit = 3       // statuses stored
};
// How the optimal basis is encoded.
enum OptimalMode : uint8_t {
  kOptimalNone = 0,      // no valid basis after the solve
  kOptimalDiff = 1,      // incoming basis + list of (index, status) changes
  kOptimalExplicit = 2   // statuses stored
};

// Model values (HiGHS ObjSense numbering): 1 minimize, -1 maximize.
struct Model {
  int64_t num_col = 0, num_row = 0;
  int32_t sense = 1;
  double offset = 0;
  std::vector<double> col_cost, col_lower, col_upper, row_lower, row_upper;
  std::vector<int32_t> start;  // CSC, size num_col + 1
  std::vector<int32_t> index;  // row indices
  std::vector<double> value;
};

struct BoundEdit {
  int32_t index;
  double lower, upper;
};

// Fully resolved record (all optional encodings expanded). Status vectors are
// column statuses then row statuses in two vectors, one byte per entry.
struct Record {
  int64_t serial = 0;
  uint8_t kind = kTreeWarm;
  bool epoch_start = false;  // a Model block immediately precedes this record
  bool fast = false;         // native used the node-resolve entry point
  std::vector<BoundEdit> col_edits, row_edits;  // vs the previous record's LP
  // Basis reinstalled before this solve (native setBasis); only trace-recorded
  // reinstalls, always present on epoch_start records.
  bool reinstalled = false;
  bool reinstall_valid = false;  // false: setBasis() with no basis (cleared)
  std::vector<uint8_t> reinstall_col, reinstall_row;
  // Serial of the most recent earlier record whose post-solve basis equals the
  // reinstalled basis exactly (same epoch dimensions), -1 if none or if no
  // valid basis was reinstalled. Matching is by 128-bit hash of the statuses.
  int64_t reinstall_source = -1;
  // Same, matching only the BASIC SET (nonbasic side statuses ignored).
  int64_t reinstall_source_basic = -1;
  // |B_reinstalled \ B_prev| against the immediately preceding record's
  // post-solve basis (column swaps a restore on the current factor needs);
  // -1 if there is no such basis (first record of an epoch, none valid).
  int32_t reinstall_basic_diff = -1;
  // Basis the native solver actually held immediately before the solve.
  bool incoming_valid = false;
  std::vector<uint8_t> incoming_col, incoming_row;
  // Native outcome.
  int32_t call_status = 0;   // HighsStatus: 0 ok, 1 warning, -1 error
  int32_t model_status = 0;  // HighsModelStatus numbering (7 = optimal, 8 = infeasible)
  double objective = 0;
  int64_t iterations = 0;
  int32_t num_primal_infeasibilities = 0, num_dual_infeasibilities = 0;
  double max_primal_infeasibility = 0, max_dual_infeasibility = 0;
  double solve_seconds = 0;  // wall time of the replayed native solve
  // The fields above are the REPLAY's own result. These are the outcome the
  // trace recorded at capture; the replay does not always reproduce it.
  int32_t captured_call_status = 0, captured_model_status = 0;
  double captured_objective = 0;
  int64_t captured_iterations = 0;
  // Set when replay and capture disagree: call or model status differ, or (for
  // a captured optimum) the objectives differ by more than 1e-7 relative.
  bool captured_disagrees = false;
  // Native basis after the solve.
  bool optimal_valid = false;
  std::vector<uint8_t> optimal_col, optimal_row;
  // Solution after the solve (sparse sampling: only some records).
  bool has_solution = false;
  std::vector<double> col_value, row_value, col_dual, row_dual;
};

constexpr int kModelStatusOptimal = 7;

namespace detail {
struct File {
  std::FILE* f = nullptr;
  ~File() { if (f) std::fclose(f); }
};
inline void fail(const std::string& m) { throw std::runtime_error("pin_workload: " + m); }
}  // namespace detail

class Writer {
 public:
  // source: free-text provenance (e.g. trace path).
  Writer(const std::string& path, const std::string& source) {
    file_.f = std::fopen(path.c_str(), "wb");
    if (!file_.f) detail::fail("cannot open " + path);
    raw(kMagic, 8);
    u32(kVersion);
    u32(0);  // reserved flags
    str(source);
  }
  void writeModel(const Model& m) {
    u8(1);
    i64(m.num_col); i64(m.num_row); i32(m.sense); f64(m.offset);
    dv(m.col_cost, m.num_col); dv(m.col_lower, m.num_col); dv(m.col_upper, m.num_col);
    dv(m.row_lower, m.num_row); dv(m.row_upper, m.num_row);
    if (int64_t(m.start.size()) != m.num_col + 1) detail::fail("start size");
    if (m.index.size() != m.value.size()) detail::fail("matrix size");
    i64(int64_t(m.value.size()));
    raw(m.start.data(), 4 * m.start.size());
    raw(m.index.data(), 4 * m.index.size());
    raw(m.value.data(), 8 * m.value.size());
    ncol_ = m.num_col; nrow_ = m.num_row;
    prev_col_.clear(); prev_row_.clear(); prev_valid_ = false;  // new epoch
  }
  void writeRecord(const Record& r) {
    const size_t n = size_t(ncol_), m = size_t(nrow_);
    u8(2);
    i64(r.serial); u8(r.kind);
    u8(uint8_t((r.epoch_start ? 1 : 0) | (r.fast ? 2 : 0) | (r.reinstalled ? 4 : 0) |
               (r.reinstall_valid ? 8 : 0) | (r.has_solution ? 16 : 0) |
               (r.captured_disagrees ? 32 : 0)));
    edits(r.col_edits); edits(r.row_edits);
    i64(r.reinstall_source); i64(r.reinstall_source_basic); i32(r.reinstall_basic_diff);
    if (r.reinstalled && r.reinstall_valid) {
      check(r.reinstall_col, r.reinstall_row);
      raw(r.reinstall_col.data(), n); raw(r.reinstall_row.data(), m);
    }
    uint8_t imode = kIncomingNone;
    if (r.incoming_valid) {
      check(r.incoming_col, r.incoming_row);
      if (prev_valid_ && r.incoming_col == prev_col_ && r.incoming_row == prev_row_)
        imode = kIncomingPrevOptimal;
      else if (r.reinstalled && r.reinstall_valid && r.incoming_col == r.reinstall_col &&
               r.incoming_row == r.reinstall_row)
        imode = kIncomingReinstalled;
      else
        imode = kIncomingExplicit;
    }
    u8(imode);
    if (imode == kIncomingExplicit) { raw(r.incoming_col.data(), n); raw(r.incoming_row.data(), m); }
    i32(r.call_status); i32(r.model_status); f64(r.objective); i64(r.iterations);
    i32(r.num_primal_infeasibilities); i32(r.num_dual_infeasibilities);
    f64(r.max_primal_infeasibility); f64(r.max_dual_infeasibility); f64(r.solve_seconds);
    i32(r.captured_call_status); i32(r.captured_model_status); f64(r.captured_objective);
    i64(r.captured_iterations);
    uint8_t omode = kOptimalNone;
    std::vector<uint32_t> diff_idx; std::vector<uint8_t> diff_val;
    if (r.optimal_valid) {
      check(r.optimal_col, r.optimal_row);
      omode = kOptimalExplicit;
      if (r.incoming_valid) {
        for (size_t j = 0; j < n; ++j)
          if (r.optimal_col[j] != r.incoming_col[j]) { diff_idx.push_back(uint32_t(j)); diff_val.push_back(r.optimal_col[j]); }
        for (size_t i = 0; i < m; ++i)
          if (r.optimal_row[i] != r.incoming_row[i]) { diff_idx.push_back(uint32_t(n + i)); diff_val.push_back(r.optimal_row[i]); }
        if (diff_idx.size() * 5 < n + m) omode = kOptimalDiff;
      }
    }
    u8(omode);
    if (omode == kOptimalDiff) {
      u32(uint32_t(diff_idx.size()));
      for (size_t k = 0; k < diff_idx.size(); ++k) { u32(diff_idx[k]); u8(diff_val[k]); }
    } else if (omode == kOptimalExplicit) {
      raw(r.optimal_col.data(), n); raw(r.optimal_row.data(), m);
    }
    if (r.has_solution) {
      dv(r.col_value, ncol_); dv(r.row_value, nrow_); dv(r.col_dual, ncol_); dv(r.row_dual, nrow_);
    }
    ++records_;
    if (omode != kOptimalNone) { prev_col_ = r.optimal_col; prev_row_ = r.optimal_row; prev_valid_ = true; }
    else prev_valid_ = false;
  }
  // Terminator: tag 255, u64 model count, u64 record count.
  void finish(uint64_t models, uint64_t records) {
    u8(255); i64(int64_t(models)); i64(int64_t(records));
    if (std::fflush(file_.f) != 0) detail::fail("flush failed");
  }
  uint64_t records() const { return records_; }

 private:
  void check(const std::vector<uint8_t>& c, const std::vector<uint8_t>& r) const {
    if (c.size() != size_t(ncol_) || r.size() != size_t(nrow_)) detail::fail("basis size mismatch");
  }
  void raw(const void* p, size_t n) {
    if (n && std::fwrite(p, 1, n, file_.f) != n) detail::fail("write failed");
  }
  void u8(uint8_t v) { raw(&v, 1); }
  void u32(uint32_t v) { raw(&v, 4); }
  void i32(int32_t v) { raw(&v, 4); }
  void i64(int64_t v) { raw(&v, 8); }
  void f64(double v) { raw(&v, 8); }
  void str(const std::string& s) { u32(uint32_t(s.size())); raw(s.data(), s.size()); }
  void dv(const std::vector<double>& v, int64_t n) {
    if (int64_t(v.size()) != n) detail::fail("vector size mismatch");
    raw(v.data(), 8 * v.size());
  }
  void edits(const std::vector<BoundEdit>& e) {
    u32(uint32_t(e.size()));
    for (const BoundEdit& x : e) { i32(x.index); f64(x.lower); f64(x.upper); }
  }
  detail::File file_;
  int64_t ncol_ = 0, nrow_ = 0;
  std::vector<uint8_t> prev_col_, prev_row_;
  bool prev_valid_ = false;
  uint64_t records_ = 0;
};

class Reader {
 public:
  enum Item { kEnd, kModel, kRecord };
  explicit Reader(const std::string& path) {
    file_.f = std::fopen(path.c_str(), "rb");
    if (!file_.f) detail::fail("cannot open " + path);
    char magic[8];
    raw(magic, 8);
    if (std::memcmp(magic, kMagic, 8) != 0) detail::fail("bad magic");
    if (u32() != kVersion) detail::fail("unsupported version");
    u32();
    source_ = str();
  }
  const std::string& source() const { return source_; }
  // Reads the next block. kModel fills `model`; kRecord fills `record`
  // (resolved against the current epoch's previous optimal basis).
  Item next(Model& model, Record& rec) {
    int c = std::fgetc(file_.f);
    if (c == EOF) detail::fail("truncated stream (no terminator)");
    if (c == 255) {
      total_models_ = uint64_t(i64()); total_records_ = uint64_t(i64());
      if (models_ != total_models_ || records_ != total_records_) detail::fail("terminator counts mismatch");
      finished_ = true;
      return kEnd;
    }
    if (c == 1) {
      model.num_col = i64(); model.num_row = i64(); model.sense = i32(); model.offset = f64();
      if (model.num_col < 0 || model.num_row < 0) detail::fail("bad dimensions");
      dv(model.col_cost, model.num_col); dv(model.col_lower, model.num_col); dv(model.col_upper, model.num_col);
      dv(model.row_lower, model.num_row); dv(model.row_upper, model.num_row);
      const int64_t nnz = i64();
      if (nnz < 0) detail::fail("bad nnz");
      model.start.resize(size_t(model.num_col) + 1); raw(model.start.data(), 4 * model.start.size());
      model.index.resize(size_t(nnz)); raw(model.index.data(), 4 * size_t(nnz));
      model.value.resize(size_t(nnz)); raw(model.value.data(), 8 * size_t(nnz));
      ncol_ = model.num_col; nrow_ = model.num_row;
      prev_valid_ = false;
      ++models_;
      return kModel;
    }
    if (c != 2) detail::fail("bad block tag");
    if (models_ == 0) detail::fail("record before model");
    const size_t n = size_t(ncol_), m = size_t(nrow_);
    rec = Record();
    rec.serial = i64(); rec.kind = u8();
    const uint8_t fl = u8();
    rec.epoch_start = fl & 1; rec.fast = fl & 2; rec.reinstalled = fl & 4;
    rec.reinstall_valid = fl & 8; rec.has_solution = fl & 16; rec.captured_disagrees = fl & 32;
    edits(rec.col_edits); edits(rec.row_edits);
    rec.reinstall_source = i64(); rec.reinstall_source_basic = i64(); rec.reinstall_basic_diff = i32();
    if (rec.reinstalled && rec.reinstall_valid) {
      rec.reinstall_col.resize(n); rec.reinstall_row.resize(m);
      raw(rec.reinstall_col.data(), n); raw(rec.reinstall_row.data(), m);
    }
    const uint8_t imode = u8();
    rec.incoming_valid = imode != kIncomingNone;
    if (imode == kIncomingPrevOptimal) {
      if (!prev_valid_) detail::fail("incoming refers to missing previous basis");
      rec.incoming_col = prev_col_; rec.incoming_row = prev_row_;
    } else if (imode == kIncomingReinstalled) {
      if (!(rec.reinstalled && rec.reinstall_valid)) detail::fail("incoming refers to missing reinstall");
      rec.incoming_col = rec.reinstall_col; rec.incoming_row = rec.reinstall_row;
    } else if (imode == kIncomingExplicit) {
      rec.incoming_col.resize(n); rec.incoming_row.resize(m);
      raw(rec.incoming_col.data(), n); raw(rec.incoming_row.data(), m);
    } else if (imode != kIncomingNone) detail::fail("bad incoming mode");
    rec.call_status = i32(); rec.model_status = i32(); rec.objective = f64(); rec.iterations = i64();
    rec.num_primal_infeasibilities = i32(); rec.num_dual_infeasibilities = i32();
    rec.max_primal_infeasibility = f64(); rec.max_dual_infeasibility = f64(); rec.solve_seconds = f64();
    rec.captured_call_status = i32(); rec.captured_model_status = i32(); rec.captured_objective = f64();
    rec.captured_iterations = i64();
    const uint8_t omode = u8();
    rec.optimal_valid = omode != kOptimalNone;
    if (omode == kOptimalDiff) {
      if (!rec.incoming_valid) detail::fail("diff without incoming basis");
      rec.optimal_col = rec.incoming_col; rec.optimal_row = rec.incoming_row;
      const uint32_t k = u32();
      for (uint32_t t = 0; t < k; ++t) {
        const uint32_t idx = u32(); const uint8_t v = u8();
        if (idx < n) rec.optimal_col[idx] = v;
        else if (idx - n < m) rec.optimal_row[idx - n] = v;
        else detail::fail("diff index out of range");
      }
    } else if (omode == kOptimalExplicit) {
      rec.optimal_col.resize(n); rec.optimal_row.resize(m);
      raw(rec.optimal_col.data(), n); raw(rec.optimal_row.data(), m);
    } else if (omode != kOptimalNone) detail::fail("bad optimal mode");
    if (rec.has_solution) {
      dv(rec.col_value, ncol_); dv(rec.row_value, nrow_); dv(rec.col_dual, ncol_); dv(rec.row_dual, nrow_);
    }
    prev_valid_ = rec.optimal_valid;
    if (prev_valid_) { prev_col_ = rec.optimal_col; prev_row_ = rec.optimal_row; }
    ++records_;
    return kRecord;
  }
  bool finished() const { return finished_; }

 private:
  void raw(void* p, size_t n) {
    if (n && std::fread(p, 1, n, file_.f) != n) detail::fail("truncated stream");
  }
  uint8_t u8() { uint8_t v; raw(&v, 1); return v; }
  uint32_t u32() { uint32_t v; raw(&v, 4); return v; }
  int32_t i32() { int32_t v; raw(&v, 4); return v; }
  int64_t i64() { int64_t v; raw(&v, 8); return v; }
  double f64() { double v; raw(&v, 8); return v; }
  std::string str() {
    const uint32_t n = u32();
    std::string s(n, '\0');
    raw(&s[0], n);
    return s;
  }
  void dv(std::vector<double>& v, int64_t n) { v.resize(size_t(n)); raw(v.data(), 8 * size_t(n)); }
  void edits(std::vector<BoundEdit>& e) {
    e.resize(u32());
    for (BoundEdit& x : e) { x.index = i32(); x.lower = f64(); x.upper = f64(); }
  }
  detail::File file_;
  std::string source_;
  int64_t ncol_ = 0, nrow_ = 0;
  std::vector<uint8_t> prev_col_, prev_row_;
  bool prev_valid_ = false, finished_ = false;
  uint64_t models_ = 0, records_ = 0, total_models_ = 0, total_records_ = 0;
};

}  // namespace pinwl

#endif
