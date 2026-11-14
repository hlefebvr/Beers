// pin-trace-bases: replay a node-LP trace natively (the same machinery as
// highs-node-lp-replay) and dump a "pin workload" stream (.pinwl) holding, per
// record, the incoming basis, bound edits, native outcome and native basis
// after the solve. See check/bilevel/pin_workload.h for the format.
//
//   pin-trace-bases [--solution K] [--allow-env-change] TRACE -o OUT.pinwl   dump (default K = 25)
//   pin-trace-bases --summary FILE.pinwl                counts per record kind
//   pin-trace-bases --verify N FILE.pinwl               re-solve N records
#include <sys/stat.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <sstream>

#include "pin_workload.h"
#include "Highs.h"
#include "util/HighsNodeLpTrace.h"

namespace {

std::vector<uint8_t> toBytes(const std::vector<HighsBasisStatus>& s) {
  std::vector<uint8_t> out(s.size());
  for (size_t i = 0; i < s.size(); ++i) out[i] = uint8_t(s[i]);
  return out;
}

struct BasisKey {
  uint64_t a, b;
  bool operator<(const BasisKey& o) const { return a != o.a ? a < o.a : b < o.b; }
};
BasisKey keyOf(const std::vector<uint8_t>& c, const std::vector<uint8_t>& r) {
  uint64_t a = 1469598103934665603ull ^ c.size(), b = 0x9e3779b97f4a7c15ull + r.size();
  for (uint8_t v : c) { a = (a ^ v) * 1099511628211ull; b = (b + v + 1) * 0xff51afd7ed558ccdull; b ^= b >> 29; }
  for (uint8_t v : r) { a = (a ^ (v + 7)) * 1099511628211ull; b = (b + v + 3) * 0xc4ceb9fe1a85ec53ull; b ^= b >> 31; }
  return {a, b};
}

BasisKey basicKeyOf(const std::vector<uint8_t>& c, const std::vector<uint8_t>& r) {
  uint64_t a = 1469598103934665603ull ^ c.size(), b = 0x9e3779b97f4a7c15ull + r.size();
  uint64_t idx = 0;
  for (const auto* v : {&c, &r})
    for (uint8_t x : *v) {
      if (x == pinwl::kBasic) { a = (a ^ idx) * 1099511628211ull; b = (b + idx + 1) * 0xff51afd7ed558ccdull; b ^= b >> 29; }
      ++idx;
    }
  return {a, b};
}

class Dumper : public HighsNodeLpReplayObserver {
 public:
  Dumper(const std::string& out, const std::string& source, int solution_every)
      : writer_(out, source), every_(solution_every) {}
  uint64_t models = 0, records = 0;
  void finish() { writer_.finish(models, records); }

  void onEpochModel(const HighsLp& in) override {
    HighsLp lp = in;
    lp.a_matrix_.ensureColwise();
    pinwl::Model m;
    m.num_col = lp.num_col_; m.num_row = lp.num_row_;
    m.sense = int(lp.sense_); m.offset = lp.offset_;
    m.col_cost = lp.col_cost_; m.col_lower = lp.col_lower_; m.col_upper = lp.col_upper_;
    m.row_lower = lp.row_lower_; m.row_upper = lp.row_upper_;
    const size_t nnz = lp.a_matrix_.value_.size();
    if (nnz >= (size_t(1) << 31)) throw std::runtime_error("nnz exceeds int32");
    m.start.assign(lp.a_matrix_.start_.begin(), lp.a_matrix_.start_.begin() + lp.num_col_ + 1);
    m.index.assign(lp.a_matrix_.index_.begin(), lp.a_matrix_.index_.begin() + nnz);
    m.value.assign(lp.a_matrix_.value_.begin(), lp.a_matrix_.value_.begin() + nnz);
    writer_.writeModel(m);
    prev_valid_ = false;
    ++models;
  }
  void beforeSolve(const HighsNodeLpReplayRecord& r, Highs& solver) override {
    rec_ = pinwl::Record();
    rec_.serial = int64_t(r.serial);
    rec_.kind = !r.tree ? pinwl::kResidentAuxiliary
        : r.epoch ? pinwl::kTreeAnchor
        : r.reinstall ? pinwl::kTreeRestore : pinwl::kTreeWarm;
    rec_.epoch_start = r.epoch; rec_.fast = r.fast;
    for (const auto& e : r.col_edits) rec_.col_edits.push_back({int32_t(e.index), e.lower, e.upper});
    for (const auto& e : r.row_edits) rec_.row_edits.push_back({int32_t(e.index), e.lower, e.upper});
    rec_.reinstalled = r.reinstall;
    if (r.reinstall && r.reinstalled_basis && r.reinstalled_basis->valid) {
      rec_.reinstall_valid = true;
      rec_.reinstall_col = toBytes(r.reinstalled_basis->col_status);
      rec_.reinstall_row = toBytes(r.reinstalled_basis->row_status);
    }
    if (rec_.reinstall_valid) {
      auto it = last_.find(keyOf(rec_.reinstall_col, rec_.reinstall_row));
      if (it != last_.end()) rec_.reinstall_source = it->second;
      auto bt = last_basic_.find(basicKeyOf(rec_.reinstall_col, rec_.reinstall_row));
      if (bt != last_basic_.end()) rec_.reinstall_source_basic = bt->second;
      if (prev_valid_ && prev_col_.size() == rec_.reinstall_col.size() &&
          prev_row_.size() == rec_.reinstall_row.size()) {
        int32_t d = 0;
        for (size_t j = 0; j < prev_col_.size(); ++j)
          d += rec_.reinstall_col[j] == pinwl::kBasic && prev_col_[j] != pinwl::kBasic;
        for (size_t i = 0; i < prev_row_.size(); ++i)
          d += rec_.reinstall_row[i] == pinwl::kBasic && prev_row_[i] != pinwl::kBasic;
        rec_.reinstall_basic_diff = d;
      }
    }
    const HighsBasis& b = solver.getBasis();
    if (b.valid) {
      rec_.incoming_valid = true;
      rec_.incoming_col = toBytes(b.col_status);
      rec_.incoming_row = toBytes(b.row_status);
    }
  }
  void afterSolve(const HighsNodeLpReplayRecord& r, Highs& solver, HighsStatus call,
                  double wall) override {
    const HighsInfo& info = solver.getInfo();
    rec_.call_status = int(call);
    rec_.model_status = int(solver.getModelStatus());
    rec_.objective = info.objective_function_value;
    rec_.iterations = info.simplex_iteration_count;
    rec_.num_primal_infeasibilities = info.num_primal_infeasibilities;
    rec_.num_dual_infeasibilities = info.num_dual_infeasibilities;
    rec_.max_primal_infeasibility = info.max_primal_infeasibility;
    rec_.max_dual_infeasibility = info.max_dual_infeasibility;
    rec_.solve_seconds = wall;
    rec_.captured_call_status = r.expected_call;
    rec_.captured_model_status = r.expected_status;
    rec_.captured_objective = r.expected_objective;
    rec_.captured_iterations = r.expected_iterations;
    rec_.captured_disagrees = rec_.model_status != r.expected_status || rec_.call_status != r.expected_call ||
        (r.expected_status == pinwl::kModelStatusOptimal &&
         !(std::isfinite(rec_.objective) && std::isfinite(r.expected_objective) &&
           std::fabs(rec_.objective - r.expected_objective) <=
               1e-7 * std::max(1.0, std::fabs(r.expected_objective))));
    const HighsBasis& b = solver.getBasis();
    if (b.valid) {
      rec_.optimal_valid = true;
      rec_.optimal_col = toBytes(b.col_status);
      rec_.optimal_row = toBytes(b.row_status);
    }
    const HighsSolution& s = solver.getSolution();
    if (rec_.model_status == pinwl::kModelStatusOptimal && s.value_valid && s.dual_valid &&
        every_ > 0 && (r.epoch || r.serial % uint64_t(every_) == 0)) {
      rec_.has_solution = true;
      rec_.col_value = s.col_value; rec_.row_value = s.row_value;
      rec_.col_dual = s.col_dual; rec_.row_dual = s.row_dual;
    }
    writer_.writeRecord(rec_);
    if (rec_.optimal_valid) {
      last_[keyOf(rec_.optimal_col, rec_.optimal_row)] = rec_.serial;
      last_basic_[basicKeyOf(rec_.optimal_col, rec_.optimal_row)] = rec_.serial;
      prev_col_ = rec_.optimal_col; prev_row_ = rec_.optimal_row;
    }
    prev_valid_ = rec_.optimal_valid;
    ++records;
  }

 private:
  std::map<BasisKey, int64_t> last_, last_basic_;
  std::vector<uint8_t> prev_col_, prev_row_;
  bool prev_valid_ = false;
  pinwl::Writer writer_;
  int every_;
  pinwl::Record rec_;
};

struct KindStats {
  uint64_t disagree = 0, n = 0, optimal = 0, zero_iter = 0, iterations = 0, edits = 0, reinstalls = 0, solutions = 0;
  double wall = 0;
};

int summary(const std::string& path) {
  pinwl::Reader reader(path);
  pinwl::Model model; pinwl::Record rec;
  KindStats stats[4];
  std::map<int, uint64_t> status;
  uint64_t models = 0;
  // Reinstall source distance buckets (record index delta).
  const char* const bucket_name[8] = {"1", "2", "3-4", "5-8", "9-16", "17-64", "65-256", ">256"};
  uint64_t matched[4] = {0, 0, 0, 0}, unmatched[4] = {0, 0, 0, 0}, dist[4][8] = {};
  uint64_t basic_only[4] = {0, 0, 0, 0}, none[4] = {0, 0, 0, 0}, diffs[4][8] = {};
  const char* const diff_name[8] = {"n/a", "1", "2", "3-4", "5-8", "9-16", "17-64", ">64"};
  for (;;) {
    const auto item = reader.next(model, rec);
    if (item == pinwl::Reader::kEnd) break;
    if (item == pinwl::Reader::kModel) {
      ++models;
      std::cout << "model " << models << ": cols=" << model.num_col << " rows=" << model.num_row
                << " nnz=" << model.value.size() << " sense=" << model.sense << '\n';
      continue;
    }
    KindStats& k = stats[rec.kind & 3];
    ++k.n; k.disagree += rec.captured_disagrees; k.optimal += rec.model_status == pinwl::kModelStatusOptimal;
    k.zero_iter += rec.iterations == 0; k.iterations += uint64_t(std::max<int64_t>(0, rec.iterations));
    k.edits += rec.col_edits.size() + rec.row_edits.size();
    k.reinstalls += rec.reinstalled; k.solutions += rec.has_solution; k.wall += rec.solve_seconds;
    ++status[rec.model_status];
    if (rec.reinstalled && rec.reinstall_valid) {
      if (rec.reinstall_source < 0) {
        if (rec.reinstall_source_basic >= 0) ++basic_only[rec.kind & 3];
        else {
          ++none[rec.kind & 3];
          const int d = rec.reinstall_basic_diff;
          diffs[rec.kind & 3][d < 0 ? 0 : d <= 1 ? 1 : d == 2 ? 2 : d <= 4 ? 3 : d <= 8 ? 4 : d <= 16 ? 5 : d <= 64 ? 6 : 7]++;
        }
      }
      if (rec.reinstall_source < 0) ++unmatched[rec.kind & 3];
      else {
        ++matched[rec.kind & 3];
        const int64_t d = rec.serial - rec.reinstall_source;
        dist[rec.kind & 3][d <= 1 ? 0 : d == 2 ? 1 : d <= 4 ? 2 : d <= 8 ? 3 : d <= 16 ? 4 : d <= 64 ? 5 : d <= 256 ? 6 : 7]++;
      }
    }
  }
  struct stat st {};
  stat(path.c_str(), &st);
  uint64_t total = 0;
  std::cout << "file=" << path << " bytes=" << st.st_size << " models=" << models << '\n';
  for (int i = 0; i < 4; ++i) {
    const KindStats& k = stats[i];
    total += k.n;
    std::cout << pinwl::kindName(i) << ": records=" << k.n << " captured_disagree=" << k.disagree << " optimal=" << k.optimal
              << " zero_iter=" << k.zero_iter << " iterations=" << k.iterations
              << " edits=" << k.edits << " reinstalls=" << k.reinstalls
              << " with_solution=" << k.solutions << " native_wall_s=" << k.wall << '\n';
  }
  for (int i = 0; i < 4; ++i) {
    std::cout << "reinstall_source " << pinwl::kindName(i) << ": matched=" << matched[i]
              << " unmatched=" << unmatched[i] << " distance(record index delta):";
    for (int b = 0; b < 8; ++b) std::cout << ' ' << bucket_name[b] << '=' << dist[i][b];
    std::cout << '\n';
    std::cout << "reinstall_provenance " << pinwl::kindName(i) << ": exact=" << matched[i]
              << " basic_set_only=" << basic_only[i] << " unmatched=" << none[i]
              << " unmatched_basic_diff:";
    for (int b = 0; b < 8; ++b) std::cout << ' ' << diff_name[b] << '=' << diffs[i][b];
    std::cout << '\n';
  }
  std::cout << "records=" << total << " model_status_counts:";
  for (const auto& p : status) std::cout << ' ' << p.first << '=' << p.second;
  std::cout << '\n';
  return 0;
}

int verify(const std::string& path, int count) {
  // Pass 1: number of verifiable records (tree record, optimal, incoming basis).
  auto candidate = [](const pinwl::Record& r) {
    return r.kind != pinwl::kResidentAuxiliary && r.model_status == pinwl::kModelStatusOptimal &&
           r.incoming_valid && r.optimal_valid;
  };
  uint64_t candidates = 0;
  {
    pinwl::Reader reader(path);
    pinwl::Model m; pinwl::Record r;
    pinwl::Reader::Item item;
    while ((item = reader.next(m, r)) != pinwl::Reader::kEnd)
      if (item == pinwl::Reader::kRecord && candidate(r)) ++candidates;
  }
  if (!candidates) { std::cout << "verify: no candidate records\n"; return 1; }
  const uint64_t want = std::min<uint64_t>(candidates, uint64_t(count));
  pinwl::Reader reader(path);
  pinwl::Model model; pinwl::Record rec;
  uint64_t seen = 0, taken = 0, bad = 0, basis_same = 0, iter_same = 0;
  double worst = 0;
  pinwl::Reader::Item item;
  while ((item = reader.next(model, rec)) != pinwl::Reader::kEnd) {
    if (item == pinwl::Reader::kModel) continue;
    // Bounds are tracked in `model` itself: apply this record's edits to it.
    if (!rec.epoch_start) {
      for (const auto& e : rec.col_edits) { model.col_lower[e.index] = e.lower; model.col_upper[e.index] = e.upper; }
      for (const auto& e : rec.row_edits) { model.row_lower[e.index] = e.lower; model.row_upper[e.index] = e.upper; }
    }
    if (!candidate(rec)) continue;
    const uint64_t k = seen++;
    if ((k * want) / candidates == ((k + 1) * want) / candidates) continue;  // evenly spaced
    ++taken;
    HighsLp lp;
    lp.num_col_ = HighsInt(model.num_col); lp.num_row_ = HighsInt(model.num_row);
    lp.sense_ = ObjSense(model.sense); lp.offset_ = model.offset;
    lp.col_cost_ = model.col_cost; lp.col_lower_ = model.col_lower; lp.col_upper_ = model.col_upper;
    lp.row_lower_ = model.row_lower; lp.row_upper_ = model.row_upper;
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_.assign(model.start.begin(), model.start.end());
    lp.a_matrix_.index_.assign(model.index.begin(), model.index.end());
    lp.a_matrix_.value_ = model.value;
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("threads", 1);
    h.setOptionValue("presolve", "off");
    h.setOptionValue("solver", "simplex");
    HighsBasis basis;
    basis.valid = true; basis.useful = true;
    for (uint8_t s : rec.incoming_col) basis.col_status.push_back(HighsBasisStatus(s));
    for (uint8_t s : rec.incoming_row) basis.row_status.push_back(HighsBasisStatus(s));
    bool ok = h.passModel(lp) != HighsStatus::kError &&
              h.setBasis(basis, "verify") != HighsStatus::kError;
    if (ok) ok = h.run() != HighsStatus::kError;
    const double obj = h.getInfo().objective_function_value;
    const double err = std::fabs(obj - rec.objective) / std::max(1.0, std::fabs(rec.objective));
    worst = std::max(worst, err);
    const bool good = ok && h.getModelStatus() == HighsModelStatus::kOptimal && err <= 1e-7;
    if (!good) {
      ++bad;
      std::cout << "verify MISMATCH serial=" << rec.serial << " status=" << int(h.getModelStatus())
                << " obj=" << obj << " dumped=" << rec.objective << '\n';
    }
    const HighsBasis& nb = h.getBasis();
    if (nb.valid && toBytes(nb.col_status) == rec.optimal_col && toBytes(nb.row_status) == rec.optimal_row)
      ++basis_same;
    iter_same += h.getInfo().simplex_iteration_count == rec.iterations;
  }
  std::cout << "verify: candidates=" << candidates << " checked=" << taken << " failures=" << bad
            << " max_rel_obj_err=" << worst << " same_optimal_basis=" << basis_same
            << " same_iterations=" << iter_same << '\n';
  return bad ? 1 : 0;
}

}  // namespace

int main(int argc, char** argv) {
  std::string trace, out, file;
  int every = 25, verify_count = 0;
  bool do_summary = false, do_verify = false;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "-o" && i + 1 < argc) out = argv[++i];
    else if (a == "--solution" && i + 1 < argc) every = std::atoi(argv[++i]);
    // accepted for old scripts: the replay no longer has env-gated levers
    else if (a == "--allow-env-change") {}
    else if (a == "--summary") do_summary = true;
    else if (a == "--verify" && i + 1 < argc) { do_verify = true; verify_count = std::atoi(argv[++i]); }
    else if (!a.empty() && a[0] != '-') (trace.empty() ? trace : file) = a;
    else { trace.clear(); out.clear(); break; }
  }
  try {
    if (do_summary && !trace.empty()) return summary(trace);
    if (do_verify && !trace.empty()) return verify(trace, verify_count);
    if (!trace.empty() && !out.empty()) {
      Dumper dumper(out, trace, every);
      HighsNodeLpReplayResult result;
      std::ostringstream report;
      const bool ok = replayNodeLpTrace(trace, result, report,
                                    /*ignore_time_limit=*/true, &dumper);
      std::cout << report.str();
      if (report.str().find("replay error") != std::string::npos) {
        std::cerr << "replay error; dump not finalized\n";
        return 1;
      }
      if (!ok) std::cout << "note: replay disagrees with the captured outcome on " << result.mismatches
                         << " records (flagged in the dump)\n";
      dumper.finish();
      std::cout << "pin-trace-bases: models=" << dumper.models << " records=" << dumper.records << '\n';
      return 0;
    }
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
  std::cerr << "Usage: pin-trace-bases [--solution K] [--allow-env-change] TRACE -o OUT.pinwl\n"
               "       pin-trace-bases --summary FILE.pinwl\n"
               "       pin-trace-bases --verify N FILE.pinwl\n";
  return 2;
}
