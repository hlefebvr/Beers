// Replay of a .pinwl workload through the pinlp DualSimplex resident engine
// (shared by beers-test-pin-dual-simplex and pin-lp-bench).  No HiGHS includes.
//
// Per epoch (model block): load the model and seed with a cold solve from the
// epoch record's incoming basis (exact DSE weights when m <= 2000).  Per
// record: apply the bound edits to the requested bounds; then
//  - reinstalled with a valid basis: if reinstall_source names a record whose
//    post-solve state is in the checkpoint cache (LRU, 128 entries, filled
//    only for records some later reinstall names: the stand-in for the tree's
//    getBasis at nodes it later returns to), activate that checkpoint and
//    solve with a full bound diff (C1 "snapshot switch");
//    otherwise a cold restore from the reinstalled statuses (refactor path:
//    exact DSE weights when m <= 2000 unless exactWeightsOnRestore is off);
//  - otherwise: warm solve with the record's edit list.
// The cutoff of every record comes from the .pinopt sidecar when present.
#ifndef CHECK_BILEVEL_PIN_REPLAY_H_
#define CHECK_BILEVEL_PIN_REPLAY_H_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <list>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "beers/lp/DualSimplex.h"
#include "pin_record_options.h"
#include "pin_workload.h"

namespace pinreplay {

struct Workload {
  std::string path;
  std::vector<pinwl::Model> models;
  std::vector<pinwl::Record> records;
  std::vector<int> modelOf;              // per record
  std::vector<double> cutoff;            // per record (objective_bound), +inf if unknown
  std::vector<pinopt::RecordOptions> options;  // per record (empty if no sidecar)
  std::unordered_set<int64_t> referenced;      // serials named by a later reinstall
  bool haveOptions = false;
};

inline std::string optionsPathFor(const std::string& pinwl) {
  std::string p = pinwl;
  const size_t dot = p.rfind(".pinwl");
  if (dot != std::string::npos) p.resize(dot);
  return p + ".pinopt";
}

// Reads models and the first maxRecords records (0 = all).
inline void loadWorkload(const std::string& path, int64_t maxRecords, Workload& w,
                         bool keepSolutions = false) {
  w = Workload();
  w.path = path;
  pinwl::Reader rd(path);
  pinwl::Model model;
  pinwl::Record rec;
  for (;;) {
    if (maxRecords > 0 && int64_t(w.records.size()) >= maxRecords) break;
    const auto item = rd.next(model, rec);
    if (item == pinwl::Reader::kEnd) break;
    if (item == pinwl::Reader::kModel) {
      w.models.push_back(model);
      continue;
    }
    if (!keepSolutions) {
      rec.col_value.clear();
      rec.row_value.clear();
      rec.col_dual.clear();
      rec.row_dual.clear();
      rec.col_value.shrink_to_fit();
      rec.row_value.shrink_to_fit();
      rec.col_dual.shrink_to_fit();
      rec.row_dual.shrink_to_fit();
    }
    // Basis vectors not needed by the replay: the post-solve basis.
    rec.optimal_col.clear();
    rec.optimal_col.shrink_to_fit();
    rec.optimal_row.clear();
    rec.optimal_row.shrink_to_fit();
    if (rec.reinstall_source >= 0) w.referenced.insert(rec.reinstall_source);
    w.modelOf.push_back(int(w.models.size()) - 1);
    w.records.push_back(std::move(rec));
  }
  w.cutoff.assign(w.records.size(), kLpInf);
  pinopt::Reader ord(optionsPathFor(path));
  if (ord.good()) {
    pinopt::RecordOptions ro;
    size_t k = 0;
    while (ord.next(ro) && k < w.records.size()) {
      if (ro.serial != w.records[k].serial) break;
      w.cutoff[k] = ro.objective_bound;
      w.options.push_back(ro);
      ++k;
    }
    w.haveOptions = k == w.records.size();
    if (!w.haveOptions) {
      w.options.clear();
      w.cutoff.assign(w.records.size(), kLpInf);
    }
  }
}

inline LpModel toLpModel(const pinwl::Model& m) {
  LpModel md;
  md.num_col = LpIndex(m.num_col);
  md.num_row = LpIndex(m.num_row);
  md.sense = m.sense == -1 ? LpSense::kMaximize : LpSense::kMinimize;
  md.offset = m.offset;
  md.col_cost = m.col_cost;
  md.col_lower = m.col_lower;
  md.col_upper = m.col_upper;
  md.row_lower = m.row_lower;
  md.row_upper = m.row_upper;
  md.a_start.assign(m.start.begin(), m.start.end());
  md.a_index.assign(m.index.begin(), m.index.end());
  md.a_value = m.value;
  return md;
}

inline void toLpBasis(const std::vector<uint8_t>& col, const std::vector<uint8_t>& row,
                      LpBasis& b) {
  b.clear();
  b.valid = true;
  b.col_status.resize(col.size());
  b.row_status.resize(row.size());
  for (size_t j = 0; j < col.size(); ++j) b.col_status[j] = LpBasisStatus(col[j]);
  for (size_t i = 0; i < row.size(); ++i) b.row_status[i] = LpBasisStatus(row[i]);
}

enum Path { kPathWarm = 0, kPathCheckpoint, kPathCold, kPathEpoch, kPathReseed, kPathCount };
inline const char* pathName(int p) {
  static const char* const names[] = {"warm", "checkpoint", "cold", "epoch", "reseed"};
  return p >= 0 && p < kPathCount ? names[p] : "?";
}

struct Outcome {
  beers::lp::PinResult result;
  int path = kPathWarm;
  bool loadFailed = false;
};

class Replayer {
 public:
  explicit Replayer(const Workload& w) : w_(w) {
    if (const char* e = std::getenv("BEERS_TEST_PIN_REPLAY_FULL_DIFF")) incrementalRestoreDiff = std::atoi(e) == 0;
  }
  beers::lp::DualSimplex& engine() { return ds_; }
  const std::vector<double>& colLower() const { return cl_; }
  const std::vector<double>& colUpper() const { return cu_; }
  const std::vector<double>& rowLower() const { return rl_; }
  const std::vector<double>& rowUpper() const { return ru_; }
  int64_t checkpointsSaved() const { return saved_; }
  int64_t checkpointHits() const { return hits_; }
  int64_t checkpointMisses() const { return misses_; }
  int64_t invalidReinstalls() const { return invalidReinstalls_; }
  int64_t restoreDiffsIncremental() const { return diffIncremental_; }
  int64_t restoreDiffsFull() const { return diffFull_; }
  bool exactWeightsOnRestore = true;  // measured: fewer restore iterations (C4 rule m <= 2000)
  size_t cacheCapacity = 128;
  // M4e: after a checkpoint hit, the bound edits since the checkpoint's
  // record are replayed (the union of the edited indices of the records in
  // between, ascending: the same applyBound calls in the same order as the
  // full diff, whose other calls are no-ops) instead of a full diff, when
  // that union is at most a quarter of n + m (BEERS_TEST_PIN_REPLAY_FULL_DIFF=1:
  // always the full diff).
  bool incrementalRestoreDiff = true;

  Outcome step(size_t k) {
    const pinwl::Record& rec = w_.records[k];
    Outcome out;
    beers::lp::PinRequest req;
    req.cutoff = w_.cutoff[k];
    if (w_.haveOptions && w_.options[k].iteration_limit > 0)
      req.iterationLimit = w_.options[k].iteration_limit;
    if (rec.epoch_start || !ds_.loaded()) {
      const pinwl::Model& m = w_.models[size_t(w_.modelOf[k])];
      const LpModel md = toLpModel(m);
      cache_.clear();
      index_.clear();
      if (!ds_.load(md)) {
        out.loadFailed = true;
        return out;
      }
      cl_ = m.col_lower;
      cu_ = m.col_upper;
      rl_ = m.row_lower;
      ru_ = m.row_upper;
      applyEdits(rec);
      LpBasis b;
      if (rec.incoming_valid) toLpBasis(rec.incoming_col, rec.incoming_row, b);
      edits_.clear();
      edits_.full = true;
      setFull();
      out.result = ds_.solveFromBasis(b, req, beers::lp::WeightMode::kExactIfSmall, &edits_);
      out.path = kPathEpoch;
    } else if (rec.reinstalled && rec.reinstall_valid) {
      applyEdits(rec);
      auto it = rec.reinstall_source >= 0 ? index_.find(rec.reinstall_source) : index_.end();
      bool done = false;
      if (it != index_.end() && ds_.activate(it->second->cp)) {
        ++hits_;
        edits_.clear();
        if (!incrementalRestoreDiff || !editsSince(it->second->record, k)) {
          edits_.clear();
          edits_.full = true;
          ++diffFull_;
        } else {
          ++diffIncremental_;
        }
        setFull();
        out.result = ds_.solve(edits_, req);
        out.path = kPathCheckpoint;
        done = true;
      }
      if (!done) {
        if (rec.reinstall_source >= 0) ++misses_;
        LpBasis b;
        toLpBasis(rec.reinstall_col, rec.reinstall_row, b);
        edits_.clear();
        edits_.full = true;
        setFull();
        out.result = ds_.solveFromBasis(
            b, req, exactWeightsOnRestore ? beers::lp::WeightMode::kExactIfSmall : beers::lp::WeightMode::kUnit,
            &edits_);
        out.path = kPathCold;
      }
    } else if (!ds_.hasState()) {
      // The previous solve declined (Unreliable): the fallback answered it
      // and the engine is reseeded from the basis the fallback left (M3:
      // seed after a native optimum), here the record's incoming basis.
      applyEdits(rec);
      LpBasis b;
      if (rec.incoming_valid) toLpBasis(rec.incoming_col, rec.incoming_row, b);
      edits_.clear();
      edits_.full = true;
      setFull();
      out.result = ds_.solveFromBasis(b, req, beers::lp::WeightMode::kExactIfSmall, &edits_);
      out.path = kPathReseed;
    } else {
      if (rec.reinstalled) ++invalidReinstalls_;
      edits_.clear();
      for (const auto& e : rec.col_edits) edits_.cols.push_back({e.index, e.lower, e.upper});
      for (const auto& e : rec.row_edits) edits_.rows.push_back({e.index, e.lower, e.upper});
      applyEdits(rec);
      out.result = ds_.solve(edits_, req);
      out.path = kPathWarm;
    }
    if (ds_.hasState() && w_.referenced.count(rec.serial)) save(rec.serial, k);
    return out;
  }

 private:
  struct Entry {
    int64_t serial;
    size_t record;  // record whose post-solve state cp holds
    beers::lp::Checkpoint cp;
  };
  // Fills edits_ with the current bounds of every index edited by records
  // (from, to] (ascending, columns and rows); false when the union exceeds
  // (n + m) / 4 or an epoch starts in between.
  bool editsSince(size_t from, size_t to) {
    const int n = ds_.numCol(), m = ds_.numRow();
    if (colMark_.size() != size_t(n)) colMark_.assign(size_t(n), 0);
    if (rowMark_.size() != size_t(m)) rowMark_.assign(size_t(m), 0);
    std::vector<int32_t>& cols = diffCols_;
    std::vector<int32_t>& rows = diffRows_;
    cols.clear();
    rows.clear();
    const size_t cap = size_t(n + m) / 4;
    bool ok = from < to;
    for (size_t r = from + 1; ok && r <= to; ++r) {
      const pinwl::Record& rec = w_.records[r];
      if (rec.epoch_start) {
        ok = false;
        break;
      }
      for (const auto& e : rec.col_edits)
        if (unsigned(e.index) < unsigned(n) && !colMark_[size_t(e.index)]) {
          colMark_[size_t(e.index)] = 1;
          cols.push_back(e.index);
        }
      for (const auto& e : rec.row_edits)
        if (unsigned(e.index) < unsigned(m) && !rowMark_[size_t(e.index)]) {
          rowMark_[size_t(e.index)] = 1;
          rows.push_back(e.index);
        }
      if (cols.size() + rows.size() > cap) ok = false;
    }
    for (int32_t j : cols) colMark_[size_t(j)] = 0;
    for (int32_t i : rows) rowMark_[size_t(i)] = 0;
    if (!ok) return false;
    std::sort(cols.begin(), cols.end());
    std::sort(rows.begin(), rows.end());
    for (int32_t j : cols) edits_.cols.push_back({j, cl_[size_t(j)], cu_[size_t(j)]});
    for (int32_t i : rows) edits_.rows.push_back({i, rl_[size_t(i)], ru_[size_t(i)]});
    return true;
  }
  void applyEdits(const pinwl::Record& rec) {
    for (const auto& e : rec.col_edits) {
      cl_[size_t(e.index)] = e.lower;
      cu_[size_t(e.index)] = e.upper;
    }
    for (const auto& e : rec.row_edits) {
      rl_[size_t(e.index)] = e.lower;
      ru_[size_t(e.index)] = e.upper;
    }
  }
  void setFull() {
    edits_.colLower = cl_.data();
    edits_.colUpper = cu_.data();
    edits_.rowLower = rl_.data();
    edits_.rowUpper = ru_.data();
  }
  void save(int64_t serial, size_t record) {
    ++saved_;
    auto it = index_.find(serial);
    if (it != index_.end()) {
      cache_.splice(cache_.begin(), cache_, it->second);
    } else if (cache_.size() >= cacheCapacity) {
      // Reuse the oldest entry's storage.
      auto last = std::prev(cache_.end());
      index_.erase(last->serial);
      last->serial = serial;
      cache_.splice(cache_.begin(), cache_, last);
      index_[serial] = cache_.begin();
    } else {
      cache_.push_front(Entry{serial, record, beers::lp::Checkpoint()});
      index_[serial] = cache_.begin();
    }
    cache_.front().record = record;
    ds_.checkpoint(cache_.front().cp);
  }

  const Workload& w_;
  beers::lp::DualSimplex ds_;
  std::vector<double> cl_, cu_, rl_, ru_;
  beers::lp::PinEdits edits_;
  std::list<Entry> cache_;
  std::unordered_map<int64_t, std::list<Entry>::iterator> index_;
  int64_t saved_ = 0, hits_ = 0, misses_ = 0, invalidReinstalls_ = 0;
  int64_t diffIncremental_ = 0, diffFull_ = 0;
  std::vector<uint8_t> colMark_, rowMark_;
  std::vector<int32_t> diffCols_, diffRows_;
};

// Agreement of our outcome with a native outcome (status numbering of the
// dump: 7 optimal, 8 infeasible, 11 objective bound).  Returns 1 agree,
// 0 disagree, -1 not required (other native status or our Unreliable).
enum Agreement { kAgreeNotRequired = -1, kDisagree = 0, kAgree = 1 };
inline int agreement(const beers::lp::PinResult& r, int nativeStatus, double nativeObjective,
                     double cutoff, bool* pruneEquivalent = nullptr) {
  using beers::lp::PinStatus;
  if (pruneEquivalent) *pruneEquivalent = false;
  if (nativeStatus != 7 && nativeStatus != 8 && nativeStatus != 11) return kAgreeNotRequired;
  if (r.status == PinStatus::kUnreliable || r.status == PinStatus::kIterationLimit ||
      r.status == PinStatus::kTimeLimit)
    return kAgreeNotRequired;
  const double tol = 1e-7 * std::max(1.0, std::fabs(nativeObjective));
  if (nativeStatus == 7) {
    if (r.status == PinStatus::kOptimal)
      return std::fabs(r.objective - nativeObjective) <= tol ? kAgree : kDisagree;
    if (r.status == PinStatus::kCutoff) {
      if (pruneEquivalent) *pruneEquivalent = true;
      return nativeObjective > cutoff - tol ? kAgree : kDisagree;
    }
    return kDisagree;
  }
  if (nativeStatus == 8) {
    if (r.status == PinStatus::kInfeasible) return kAgree;
    if (r.status == PinStatus::kCutoff) {
      if (pruneEquivalent) *pruneEquivalent = true;
      return kAgree;
    }
    return kDisagree;
  }
  // Native objective bound (cutoff).
  if (r.status == PinStatus::kCutoff) return kAgree;
  if (r.status == PinStatus::kInfeasible) {
    if (pruneEquivalent) *pruneEquivalent = true;
    return kAgree;
  }
  if (r.status == PinStatus::kOptimal) {
    if (pruneEquivalent) *pruneEquivalent = true;
    const double bound = std::isfinite(cutoff) ? cutoff : nativeObjective;
    return r.objective > bound - tol ? kAgree : kDisagree;
  }
  return kDisagree;
}

}  // namespace pinreplay

#endif
