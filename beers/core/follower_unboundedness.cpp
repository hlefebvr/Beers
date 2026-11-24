// Optional preprocessing on the original follower recession cone.
#include "beers/core/follower_unboundedness.h"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

#include "Highs.h"
#include "beers/data/aux_lp.h"
#include "beers/lp_iface/LpSolverInterface.h"

namespace beers::core {
namespace {
using Clock = std::chrono::steady_clock;

// An error-free floating expansion retains the EXACT dot-product sign of
// double coefficients and double candidate values. Ordinary feasibility
// tolerances can certify a false ray in a nearly dependent equality system,
// or after HiGHS drops a small matrix entry. Equality must be exact here;
// rejecting an approximate valid direction merely falls back to KKT.
class ExactSum {
 public:
  bool add_product(double a, double b) {
    if (a == 0 || b == 0) return true;
    int ae, be;
    std::frexp(a, &ae);
    std::frexp(b, &be);
    // Every possible product bit must remain normal, including the FMA
    // residual. long double is only double on Apple ARM and on MSVC.
    // This sufficient guard deliberately rejects extreme underflow cases.
    if (ae + be - 2 * std::numeric_limits<double>::digits <
        std::numeric_limits<long double>::min_exponent - 1)
      return false;
    const long double x = a, y = b;
    const long double product = x * y;
    if (!std::isfinite(product)) return false;
    const long double error = std::fma(x, y, -product);
    return std::isfinite(error) && add(error) && add(product);
  }

  int sign() const {
    if (terms_.empty()) return 0;
    return terms_.back() > 0 ? 1 : -1;
  }

 private:
  bool add(long double x) {
    if (x == 0) return true;
    scratch_.clear();
    for (long double y : terms_) {
      const long double sum = x + y;
      const long double y_virtual = sum - x;
      const long double error = (x - (sum - y_virtual)) + (y - y_virtual);
      if (!std::isfinite(sum) || !std::isfinite(error)) return false;
      if (error != 0) scratch_.push_back(error);
      x = sum;
    }
    if (x != 0) scratch_.push_back(x);
    terms_.swap(scratch_);
    return true;
  }
  std::vector<long double> terms_, scratch_;
};

bool certificate(const HighsLp& lp, const std::vector<double>& direction,
                 Clock::time_point deadline, double& improvement) {
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#endif
  if (std::fegetround() != FE_TONEAREST ||
      !std::numeric_limits<double>::is_iec559 ||
      !std::numeric_limits<long double>::is_iec559 ||
      direction.size() != size_t(lp.num_col_)) return false;
  ExactSum exact_objective;
  long double value = 0, scale = 0;
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    if ((j & 4095) == 0 && Clock::now() >= deadline) return false;
    const double r = direction[j];
    // No feasibility tolerance around zero: a boxed coordinate MUST be
    // zero, and a one-sided coordinate must have the right sign.
    if (!std::isfinite(r) || r < lp.col_lower_[j] ||
        r > lp.col_upper_[j]) return false;
    if (!exact_objective.add_product(lp.col_cost_[j], r)) return false;
    const long double term = static_cast<long double>(lp.col_cost_[j]) * r;
    value += term;
    scale += std::abs(static_cast<long double>(lp.col_cost_[j]));
  }
  // A tiny or cancellation-sensitive objective remains inconclusive.
  if (exact_objective.sign() <= 0 ||
      !std::isfinite(value) || !std::isfinite(scale) ||
      !(value > 1e-9L * std::max(1.0L, scale))) return false;
  for (HighsInt i = 0; i < lp.num_row_; ++i) {
    if ((i & 4095) == 0 && Clock::now() >= deadline) return false;
    ExactSum residual;
    for (HighsInt k = lp.a_matrix_.start_[i];
         k < lp.a_matrix_.start_[i + 1]; ++k) {
      if ((k & 4095) == 0 && Clock::now() >= deadline) return false;
      if (!residual.add_product(lp.a_matrix_.value_[k],
                                direction[lp.a_matrix_.index_[k]]))
        return false;
    }
    if (lp.row_lower_[i] == 0 ? residual.sign() != 0
                            : residual.sign() > 0) return false;
  }
  improvement = static_cast<double>(value);
  return Clock::now() < deadline;
}

// A simplex direction may contain 1/9, which has no exact double
// representation. Recover small rational coordinates, clear their common
// denominator and normalize by a POWER OF TWO. The resulting dyadic vector
// is only a candidate: certificate() must still verify every original row
// exactly. This never treats an approximate residual as feasibility.
bool rational_direction(const std::vector<double>& direction,
                        Clock::time_point deadline,
                        std::vector<double>& candidate) {
  constexpr std::int64_t max_common = std::int64_t(1) << 50;
  std::vector<int> numerators(direction.size()), denominators(direction.size());
  std::int64_t common = 1;
  for (size_t j = 0; j < direction.size(); ++j) {
    if ((j & 4095) == 0 && Clock::now() >= deadline) return false;
    const double value = direction[j];
    if (!std::isfinite(value) || std::abs(value) > 2) return false;
    int denominator = 0, numerator = 0;
    for (int d = 1; d <= 64; ++d) {
      const double rounded = std::round(value * d);
      if (std::abs(value - rounded / d) <= 1e-10) {
        denominator = d;
        numerator = int(rounded);
        break;
      }
    }
    if (!denominator) return false;
    const auto factor = denominator / std::gcd(common, std::int64_t(denominator));
    if (common > max_common / factor) return false;
    common *= factor;
    numerators[j] = numerator;
    denominators[j] = denominator;
  }
  // All integer coordinates have magnitude <= 2*common <= 2^51, so their
  // conversion to double and power-of-two normalization are exact.
  std::int64_t magnitude = 0;
  for (size_t j = 0; j < direction.size(); ++j) {
    if ((j & 4095) == 0 && Clock::now() >= deadline) return false;
    const std::int64_t integer = numerators[j] * (common / denominators[j]);
    magnitude = std::max(magnitude, std::abs(integer));
  }
  std::int64_t divisor = 1;
  while (divisor < magnitude) divisor *= 2;
  candidate.resize(direction.size());
  for (size_t j = 0; j < direction.size(); ++j) {
    if ((j & 4095) == 0 && Clock::now() >= deadline) return false;
    const std::int64_t integer = numerators[j] * (common / denominators[j]);
    candidate[j] = double(integer) / double(divisor);
  }
  return Clock::now() < deadline;
}
}  // namespace

FollowerUnboundednessResult check_follower_unboundedness(
    const util::InstanceData& data, int threads, Clock::time_point deadline,
    double work_limit, const FeatureControlFields& controls) {
  FollowerUnboundednessResult result;
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  // These modes can invalidate infinity-bound tests as well as exact sums.
  // Refuse the whole rule before scanning data or invoking the LP solver.
  result.reason = "inconclusive: unsupported floating-point arithmetic";
  return result;
#endif
  result.reason = "inconclusive: check budget exhausted";
  auto expired = [&] { return Clock::now() >= deadline; };
  if (expired()) return result;
  if (data.Gl.num_nonzeros() || data.Hl.num_nonzeros()) {
    result.reason = "inconclusive: nonlinear follower objective";
    return result;
  }
  // Deterministic structural admission charge. Scans/certificate recovery
  // have fixed, size-bounded loops; the remaining allowance bounds the LP.
  // This is a policy proxy, not a calibration of those non-LP operations.
  const double structural_work = 1.0 + 8.0 *
      (double(data.ll_num_primal_vars) + double(data.ll_num_primal_constraints) +
       double(data.D.num_nonzeros()) + double(data.dl.num_nonzeros()));
  if (std::isnan(work_limit) || work_limit < structural_work) {
    result.work = std::max(0.0, work_limit);
    result.reason = "inconclusive: deterministic structural budget exhausted";
    return result;
  }
  result.work = structural_work;
  HighsLp lp;
  lp.num_col_ = data.ll_num_primal_vars;
  lp.num_row_ = data.ll_num_primal_constraints;
  const int col_offset = data.ul_num_primal_vars;
  const int row_offset = data.ul_num_primal_constraints;
  if (lp.num_col_ < 0 || lp.num_row_ < 0 || col_offset < 0 || row_offset < 0 ||
      data.primal_vars.size() < col_offset + lp.num_col_ ||
      data.constraint_sense.size() < size_t(row_offset + lp.num_row_)) {
    result.reason = "inconclusive: inconsistent follower data";
    return result;
  }
  lp.sense_ = ObjSense::kMaximize;
  lp.col_lower_.resize(lp.num_col_);
  lp.col_upper_.resize(lp.num_col_);
  bool boxed = true;
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    if ((j & 4095) == 0 && expired()) return result;
    const double lb = data.primal_vars.lb(col_offset + j);
    const double ub = data.primal_vars.ub(col_offset + j);
    if (std::isnan(lb) || std::isnan(ub) || lb > ub) {
      result.reason = "inconclusive: invalid original follower bounds";
      return result;
    }
    const bool lower = lb > -kHighsInf;
    const bool upper = ub < kHighsInf;
    lp.col_lower_[j] = lower ? 0 : -1;
    lp.col_upper_[j] = upper ? 0 : 1;
    boxed &= lower && upper;
  }
  if (boxed) {
    result.outcome = FollowerUnboundednessOutcome::kBoxed;
    result.reason = "bypassed: all original follower variables boxed";
    return result;
  }
  lp.col_cost_.assign(lp.num_col_, 0);
  for (int k = 0; k < data.dl.num_nonzeros(); ++k) {
    if ((k & 4095) == 0 && expired()) return result;
    const int j = data.dl.index(k) - col_offset;
    if (j < 0 || j >= lp.num_col_ || !std::isfinite(data.dl.value(k))) {
      result.reason = "inconclusive: invalid follower objective";
      return result;
    }
    lp.col_cost_[j] += data.dl.value(k);
    if (!std::isfinite(lp.col_cost_[j])) return result;
  }
  // Each box contribution is nonnegative; test its sign rather than summing
  // into a double (which could overflow or underflow). This is EXACTLY the
  // test max_{r in box} dl'r == 0, with no objective tolerance.
  bool zero_box_objective = true;
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    if ((j & 4095) == 0 && expired()) return result;
    zero_box_objective &= !((lp.col_cost_[j] > 0 && lp.col_upper_[j] > 0) ||
                            (lp.col_cost_[j] < 0 && lp.col_lower_[j] < 0));
  }
  if (zero_box_objective) {
    result.outcome = FollowerUnboundednessOutcome::kZeroBoxObjective;
    result.reason = "bypassed: direction box objective is exactly zero";
    return result;
  }
  lp.row_lower_.assign(lp.num_row_, -kHighsInf);
  lp.row_upper_.assign(lp.num_row_, 0);
  for (HighsInt i = 0; i < lp.num_row_; ++i) {
    if ((i & 4095) == 0 && expired()) return result;
    const char sense = data.constraint_sense[row_offset + i];
    if (sense == '=') lp.row_lower_[i] = 0;
    else if (sense != '<') {
      result.reason = "inconclusive: unsupported follower row sense";
      return result;
    }
  }
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_.assign(lp.num_row_ + 1, 0);
  for (int k = 0; k < data.D.num_nonzeros(); ++k) {
    if ((k & 4095) == 0 && expired()) return result;
    const int i = data.D.row(k) - row_offset;
    const int j = data.D.col(k) - col_offset;
    if (i < 0 || i >= lp.num_row_ || j < 0 || j >= lp.num_col_ ||
        !std::isfinite(data.D.value(k))) {
      result.reason = "inconclusive: invalid original follower matrix";
      return result;
    }
    ++lp.a_matrix_.start_[i + 1];
  }
  for (HighsInt i = 0; i < lp.num_row_; ++i) {
    if ((i & 4095) == 0 && expired()) return result;
    lp.a_matrix_.start_[i + 1] += lp.a_matrix_.start_[i];
  }
  lp.a_matrix_.index_.resize(data.D.num_nonzeros());
  lp.a_matrix_.value_.resize(data.D.num_nonzeros());
  auto next = lp.a_matrix_.start_;
  for (int k = 0; k < data.D.num_nonzeros(); ++k) {
    if ((k & 4095) == 0 && expired()) return result;
    const int i = data.D.row(k) - row_offset;
    const auto p = next[i]++;
    lp.a_matrix_.index_[p] = data.D.col(k) - col_offset;
    lp.a_matrix_.value_[p] = data.D.value(k);
  }
  if (expired()) return result;
  // The direction LP, on the LP interface.  Not an aux_lp preset: no
  // HiGHS tuning, presolve on, dual simplex, `threads` exactly as given (it
  // runs on the main thread in the bilevel presolve, possibly its first
  // solve, so it must not create that thread's scheduler at another size).
  // With bilevel_simplex_solver=beers-lp and its control on, the engine
  // answers it: the cold route behind the LP presolve.
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOn;
  settings.method = LpMethod::kDualSimplex;
  settings.threads = LpThreads::kFixed;
  settings.num_threads = threads;
  std::unique_ptr<LpSolverInterface> aux =
      util::make_owned_lp(controls, util::AuxLpOwner::kFollowerCheck);
  if (!aux || threads < 0 || aux->configure(settings) == LpReturn::kError) {
    result.reason = "inconclusive: auxiliary options rejected";
    return result;
  }
  if (util::aux_lp_load(*aux, lp) == LpReturn::kError) {
    result.reason = "inconclusive: auxiliary model rejected";
    return result;
  }
  const double remaining = std::chrono::duration<double>(deadline - Clock::now()).count();
  if (remaining <= 0) return result;
  LpSolveRequest request;
  request.hints = util::aux_lp_hints(*aux);
  request.time_limit = remaining;
  if (work_limit < kLpInf) request.work_limit = work_limit - structural_work;
  result.lp_solved = true;
  LpSolveResult solved;
  const LpReturn rc = aux->solve(request, solved);
  result.work += solved.work;
  bool certified = false;
  if (rc != LpReturn::kError && aux->primalValuesValid()) {
    const auto& direction = aux->colValues();
    certified = certificate(lp, direction, deadline, result.improvement);
    if (!certified && !expired() && aux->objectiveValue() > 0) {
      std::vector<double> candidate;
      certified = rational_direction(direction, deadline, candidate) &&
                  certificate(lp, candidate, deadline, result.improvement);
    }
  }
  if (certified) {
    result.outcome = FollowerUnboundednessOutcome::kImprovingDirection;
    result.reason = "follower unbounded: validated improving recession direction";
  } else if (!expired() && rc != LpReturn::kError &&
             solved.status == LpStatus::kOptimal &&
             aux->objectiveValue() == 0) {
    result.outcome = FollowerUnboundednessOutcome::kNoImprovingDirection;
    result.reason = "no improving direction found (auxiliary optimum zero)";
  } else if (!expired()) {
    result.reason = "inconclusive: no validated improving direction";
  }
  return result;
}
}  // namespace beers::core
