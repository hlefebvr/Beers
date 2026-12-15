/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/LambdaCleanupTrace.cpp
 * @brief BEERS_LAMBDA_CLEANUP_TRACE capture (format: LambdaCleanupTrace.h).
 */
#include "beers/mip/LambdaCleanupTrace.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <mutex>

#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/ComplementarityPairValue.h"
#include "beers/mip/LambdaCleanup.h"

namespace beers {
namespace mip {

namespace lambda_cleanup_trace {
namespace detail {

struct File {
  FILE* f = nullptr;
  std::mutex mu;
  int next_id = 0;
};
static File& file() {
  static File* t = [] {
    File* x = new File;
    if (const char* e = std::getenv("BEERS_LAMBDA_CLEANUP_TRACE"))
      x->f = std::fopen(e, "w");
    return x;
  }();
  return *t;
}
static void putDouble(std::string& out, double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), " %a", v);
  out += buf;
}
static void putInt(std::string& out, long long v) {
  char buf[24];
  std::snprintf(buf, sizeof(buf), " %lld", v);
  out += buf;
}
static void write(const std::string& text) {
  File& t = file();
  std::lock_guard<std::mutex> lock(t.mu);
  std::fwrite(text.data(), 1, text.size(), t.f);
}

}  // namespace detail

bool enabled() { return detail::file().f != nullptr; }

void model(LambdaCleanupWorker& worker, int64_t generation,
           const LpModel& model, LpCount iteration_limit,
           bool rows_self_contained, double feastol,
           const std::vector<HighsInt>& mixed_rows) {
  using detail::putDouble;
  using detail::putInt;
  detail::File& t = detail::file();
  if (worker.trace_id < 0) {
    std::lock_guard<std::mutex> lock(t.mu);
    worker.trace_id = t.next_id++;
  }
  worker.trace_path.clear();
  std::string out = "M";
  putInt(out, worker.trace_id);
  putInt(out, (long long)generation);
  putInt(out, model.num_col);
  putInt(out, model.num_row);
  putInt(out, (long long)model.a_index.size());
  putInt(out,
         iteration_limit >= kLpCountInf ? -1LL : (long long)iteration_limit);
  putInt(out, rows_self_contained ? 1 : 0);
  putDouble(out, feastol);
  auto vec = [&](const char* tag, const std::vector<double>& v) {
    out += "\n";
    out += tag;
    for (double x : v) putDouble(out, x);
  };
  vec("c", model.col_cost);
  vec("l", model.col_lower);
  vec("u", model.col_upper);
  vec("L", model.row_lower);
  vec("U", model.row_upper);
  out += "\ns";
  for (LpIndex k : model.a_start) putInt(out, (long long)k);
  out += "\ni";
  for (LpIndex k : model.a_index) putInt(out, (long long)k);
  vec("v", model.a_value);
  out += "\nx";
  putInt(out, (long long)mixed_rows.size());
  for (HighsInt r : mixed_rows) putInt(out, r);
  out += "\n";
  detail::write(out);
  std::fflush(t.f);
}

void outcome(LambdaCleanupWorker& worker, bool changed,
             int64_t num_candidates) {
  const int64_t call = worker.trace_last_call;
  worker.trace_last_call = -1;
  if (call < 0 || !enabled()) return;
  std::string text = "Q";
  detail::putInt(text, (long long)worker.trace_id);
  detail::putInt(text, (long long)call);
  detail::putInt(text, changed ? 1 : 0);
  detail::putInt(text, (long long)num_candidates);
  text += "\n";
  detail::write(text);
}

Call::~Call() {
  if (!on) return;
  text_ += "E";
  detail::putInt(text_, result);
  detail::putInt(text_, (long long)cand_.size());
  for (const auto& pc : cand_)
    detail::putDouble(text_, has_cleaned && pc.second >= 0 &&
                                     pc.second < (HighsInt)cleaned.size()
                                 ? cleaned[pc.second]
                                 : std::nan(""));
  text_ += "\n";
  detail::write(text_);
}

void Call::begin(
    LambdaCleanupWorker& worker, BeersObjectLp& lp,
    const std::vector<ComplementarityPairValue>& pv,
    HighsInt numpairs, const std::vector<HighsInt>& pair_dual_col,
    double feastol) {
  using detail::putDouble;
  using detail::putInt;
  on = true;
  const int64_t call = worker.trace_calls++;
  worker.trace_last_call = call;
  int64_t parent = -1;
  const int depth = worker.trace_depth;
  if (depth >= 0) {
    if ((int)worker.trace_path.size() > depth) worker.trace_path.resize(depth);
    for (int d = (int)worker.trace_path.size() - 1; d >= 0; --d)
      if (worker.trace_path[d] >= 0) {
        parent = worker.trace_path[d];
        break;
      }
    worker.trace_path.resize(depth + 1, -1);
    worker.trace_path[depth] = call;
  }
  LpBasis basis;
  uint64_t hash = 1469598103934665603ULL;
  lp.getBasis(basis);
  if (basis.valid) {
    for (LpBasisStatus st : basis.col_status) {
      hash ^= (uint64_t)st + 1;
      hash *= 1099511628211ULL;
    }
    for (LpBasisStatus st : basis.row_status) {
      hash ^= (uint64_t)st + 1;
      hash *= 1099511628211ULL;
    }
  } else {
    hash = 0;
  }
  text_ = "C";
  putInt(text_, worker.trace_id);
  putInt(text_, (long long)call);
  putInt(text_, (long long)parent);
  putInt(text_, depth);
  char hb[24];
  std::snprintf(hb, sizeof(hb), " %016llx", (unsigned long long)hash);
  text_ += hb;
  text_ += "\nK";
  std::string body;
  for (HighsInt i = 0; i < numpairs; ++i) {
    if (!pv[i].valid || pv[i].violation <= feastol) continue;
    cand_.emplace_back(i, pair_dual_col[i]);
    putInt(body, i);
    putInt(body, pair_dual_col[i]);
    putDouble(body, pv[i].primal);
    putDouble(body, pv[i].dual);
  }
  putInt(text_, (long long)cand_.size());
  text_ += body;
  text_ += "\n";
}

void Call::edits(const char* tag, const std::vector<LpIndex>& idx,
                 const std::vector<double>& v1, const std::vector<double>& v2,
                 bool two) {
  if (!on) return;
  text_ += tag;
  detail::putInt(text_, (long long)idx.size());
  for (size_t k = 0; k < idx.size(); ++k) {
    detail::putInt(text_, (long long)idx[k]);
    detail::putDouble(text_, v1[k]);
    if (two) detail::putDouble(text_, v2[k]);
  }
  text_ += "\n";
}

void Call::solve(char kind, LpReturn status, const LpSolveResult& out,
                 long long nanoseconds) {
  if (!on) return;
  text_ += "S ";
  text_ += kind;
  detail::putInt(text_, status == LpReturn::kError ? -1 : (int)out.status);
  detail::putDouble(text_, out.objective);
  detail::putInt(text_, (long long)out.simplex_iterations);
  detail::putInt(text_, nanoseconds);
  text_ += "\n";
}

void Call::node(int64_t node_iters, int64_t weighted) {
  if (!on) return;
  text_ += "N";
  detail::putInt(text_, (long long)node_iters);
  detail::putInt(text_, (long long)weighted);
  text_ += "\n";
}

}  // namespace lambda_cleanup_trace

}  // namespace mip
}  // namespace beers
