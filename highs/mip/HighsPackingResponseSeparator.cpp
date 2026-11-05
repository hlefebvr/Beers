#include "mip/HighsPackingResponseSeparator.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <vector>

#include "lp_data/HighsCallback.h"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsCutSense.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipHeuristicHook.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPackingResponseIntersectionCuts.h"

namespace {
using Clock = std::chrono::steady_clock;
namespace ic = highs_packing_response_ic;
constexpr long double infinity = std::numeric_limits<long double>::infinity();
long double down(long double v) { return std::nextafter(v, -infinity); }
long double up(long double v) { return std::nextafter(v, infinity); }
struct Interval {
  long double lower, upper;
  Interval(long double lo = 0., long double hi = 0.) : lower(lo), upper(hi) {}
};
Interval multiply(double a, double b) {
  if (a == 0 || b == 0) return {};
  if (a == 1) return {b, b};
  if (a == -1) return {-b, -b};
  const long double v = (long double)a * b;
  return {down(v), up(v)};
}
void add(Interval& a, Interval b) {
  if (b.lower == 0 && b.upper == 0) return;
  if (a.lower == 0 && a.upper == 0) { a = b; return; }
  a.lower = down(a.lower + b.lower);
  a.upper = up(a.upper + b.upper);
}
bool finite(long double v) { return std::isfinite(v) && std::abs(v) < kHighsInf; }

// First version accepts only unchanged surviving columns and literal
// fixed boxes of the original solving model. The general affine postsolve
// builder uses approximate composition and coefficient dropping, so its
// returned doubles are not an independent exact mapping certificate.
bool map_facets(HighsMipSolverData& data, const HighsMipSolver& mip,
                 const HighsLp& current, const HighsPackingResponseFreeSet& source,
                 std::vector<ic::Facet>& output, std::string& why) {
  if (source.published_num_col != mip.orig_model_->num_col_ || source.facets.empty()) {
    why = "original free-set width or facets differ"; return false;
  }
  std::vector<HighsInt> support;
  for (const auto& f : source.facets) {
    if (f.index.size() != f.value.size() || !std::isfinite(f.upper)) {
      why = "malformed original facet"; return false;
    }
    for (HighsInt j : f.index) {
      if (j < 0 || j >= source.published_num_col) {
        why = "original facet index outside model"; return false;
      }
      support.push_back(j);
    }
  }
  std::sort(support.begin(), support.end());
  support.erase(std::unique(support.begin(), support.end()), support.end());
  HighsMipSolverData::PresolvedColMap recovery;
  if (mip.model_ != mip.orig_model_)
    recovery = data.buildPresolvedColMap(current.num_col_);
  for (const auto& f : source.facets) {
    std::map<HighsInt, Interval> coefficients;
    Interval constant;
    for (size_t k = 0; k < f.index.size(); ++k) {
      if (!std::isfinite(f.value[k])) { why = "nonfinite original facet"; return false; }
      const HighsInt original = f.index[k];
      const double lower = mip.orig_model_->col_lower_[original];
      const double upper = mip.orig_model_->col_upper_[original];
      if (lower == upper && finite(lower)) {
        add(constant, multiply(f.value[k], lower));
        continue;
      }
      if (mip.model_ == mip.orig_model_) {
        add(coefficients[f.index[k]], {f.value[k], f.value[k]});
        continue;
      }
      const HighsInt mapped = recovery.identityMapped(original);
      if (mapped < 0 || mapped >= current.num_col_) {
        why = "facet column removed or transformed; exact identity required"; return false;
      }
      add(coefficients[mapped], {f.value[k], f.value[k]});
    }
    ic::Facet target;
    long double loss = 0.;
    for (const auto& term : coefficients) {
      const HighsInt j = term.first;
      const auto interval = term.second;
      if (!finite(interval.lower) || !finite(interval.upper)) {
        why = "nonfinite mapped coefficient enclosure"; return false;
      }
      const double value = (double)(interval.lower + (interval.upper-interval.lower)/2);
      const bool exact = interval.lower == value && interval.upper == value;
      const long double lo = exact ? 0. : down(interval.lower-value);
      const long double hi = exact ? 0. : up(interval.upper-value);
      if (lo != 0 || hi != 0) {
        const double lower = current.col_lower_[j], upper = current.col_upper_[j];
        if (!finite(lower) || !finite(upper)) {
          why = "unbounded mapped-facet rounding error"; return false;
        }
        const long double maximum = std::max({lo*lower, lo*upper, hi*lower, hi*upper});
        loss = up(loss + up(maximum));
      }
      if (value != 0) { target.index.push_back(j); target.value.push_back(value); }
    }
    const long double upper = down(down((long double)f.upper-constant.upper)-loss);
    target.upper = std::nextafter((double)upper, -std::numeric_limits<double>::infinity());
    if (!finite(upper) || !std::isfinite(target.upper)) {
      why = "mapped free-set threshold not finite"; return false;
    }
    if (target.index.empty()) {
      if (!(target.upper > 0)) { why = "mapped free region is empty"; return false; }
      continue;  // This outside branch is impossible on the entire domain.
    }
    output.push_back(std::move(target));
  }
  if (output.empty()) { why = "all mapped facets constant"; return false; }
  return true;
}
}  // namespace

HighsPackingResponseSeparator::HighsPackingResponseSeparator(const HighsMipSolver& mip)
    : HighsSeparator(mip, "Separation: Packing response"), mip_(mip) {
  highsLogUser(mip_.options_mip_->log_options, HighsLogType::kInfo,
      "[packing-response-intersection] registered=1 root_only=1 max_calls=3 max_seconds=2\n");
}

void HighsPackingResponseSeparator::separateLpSolution(
    HighsLpRelaxation& lp, HighsLpAggregator&, HighsTransformedLp&,
    HighsCutPool& pool) {
  if (!mip_.mipdata_ || !mip_.mipdata_->root_eval_active_ ||
      nodeDepth() != 0 || mip_.submip ||
      mip_.mipdata_->packing_response_cut_calls_ >= 3 ||
      mip_.mipdata_->packing_response_cut_seconds_ >= 2. ||
      mip_.options_mip_->threads != 1 || !mip_.callback_ ||
      lpBackendFromOptions(*mip_.options_mip_) != LpBackendKind::kHiGHS)
    return;
  auto* hook = mip_.callback_->mip_heuristic_hook;
  if (!hook || !hook->responseIntersectionEnabled()) return;
  auto& attempts_ = mip_.mipdata_->packing_response_cut_calls_;
  auto& seconds_ = mip_.mipdata_->packing_response_cut_seconds_;
  const auto start = Clock::now();
  ++attempts_;
  bool response_valid = false, certified = false, pooled = false;
  size_t facets = 0;
  std::string why;
  auto remaining = [&] { return std::min(2.-seconds_,
      mip_.options_mip_->time_limit-mip_.timer_.read())-
      std::chrono::duration<double>(Clock::now()-start).count(); };
  auto report = [&] {
    seconds_ += std::chrono::duration<double>(Clock::now()-start).count();
    highsLogUser(mip_.options_mip_->log_options, HighsLogType::kInfo,
        "[packing-response-intersection] call=%d response_valid=%d facets=%d certified=%d pooled=%d seconds=%.9g reason=%s\n",
        int(attempts_), int(response_valid), int(facets), int(certified), int(pooled), seconds_, why.c_str());
  };
  try {
    if (!(remaining() > 0) || !lp.getSolution().value_valid) {
      why = "no root point or remaining allowance"; report(); return;
    }
    HighsSolution original;
    original.col_value = lp.colValues();
    original.value_valid = true;
    auto& data = *mip_.mipdata_;
    data.postSolveStack.undoPrimal(*mip_.options_mip_, original);
    HighsPackingResponseFreeSet source;
    response_valid = hook->responseFreeSet(original.col_value, std::min(.25, remaining()), source);
    if (!response_valid) { why = source.reason; report(); return; }
    if (!(remaining() > 0)) { why = "provider exhausted allowance"; report(); return; }
    HighsLp current;
    lp.exportLp(current);
    std::vector<ic::Facet> mapped;
    if (!map_facets(data, mip_, current, source, mapped, why)) { report(); return; }
    facets = mapped.size();
    ic::Settings settings;
    settings.time_limit = remaining();
    settings.small_matrix_value = mip_.options_mip_->small_matrix_value;
    if (!(settings.time_limit > 0)) { why = "mapping exhausted allowance"; report(); return; }
    auto cut = ic::generate_cut(lp, mapped, settings);
    certified = cut.valid;
    why = cut.reason;
    if (cut.valid && remaining() > 0) {
      const HighsInt row = pool.addCut(mip_, cut.index.data(), cut.value.data(),
          cut.index.size(), cut.rhs, HighsCutSense::kGe,
          /*integral=*/false, /*propagate=*/false, /*extractCliques=*/false);
      pooled = row >= 0;
      if (pooled) {
        std::ostringstream witness;
        witness << std::setprecision(17)
            << "[packing-response-intersection-witness] call=" << attempts_
            << " profit_lower=" << source.lower_profit << " q=";
        for (size_t i = 0; i < source.response.size(); ++i) {
          if (i) witness << ',';
          witness << source.response[i];
        }
        witness << '\n';
        highsLogUser(mip_.options_mip_->log_options, HighsLogType::kInfo, "%s", witness.str().c_str());
      }
    }
    report();
  } catch (const std::exception& error) {
    why = error.what(); report();
  } catch (...) {
    why = "packing response separator exception"; report();
  }
}
