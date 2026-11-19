// -----------------------------------------------------------------------------
/// @file
/// @brief  Original-space check consistency at large row magnitudes (#38).
///
///         HighsMipSolver::solutionFeasible (the incumbent gate) and
///         HighsMipSolver::verifyComplementarityInOriginalSpace (the final
///         check, whose failure turns the status into kSolveError) must give
///         the SAME verdict on every point, and inside solutionFeasible the
///         row-bound test and the row-pair test must round alike.
///
///         The row is of the trento1_0_100 `UB` type: b = 1e10, 1000 terms of
///         1e7 (activity ~1e10 in total) plus a tail of 2^-20 terms, i.e.
///         half an ulp of 1e10 each.  With the tail set to 2k such terms the
///         compensated activity (calculateRowValuesQuad) is b + k ulp
///         exactly, while a plain-double accumulation rounds every half-ulp
///         step back to b (ties to even).  ulp(1e10) = 2^-19 = 1.9e-6 exceeds
///         the 1e-6 tolerance, so:
///          - the stock row-bound test (`value < lower - tol`) accepts
///            |k| = 1 (b -/+ tol rounds to b -/+ 1 ulp) and rejects |k| = 2;
///          - a residual-form pair test (fabs(b - a) <= tol) rejects |k| = 1;
///          - a plain-double final check sees residual 0 for every k.
///
///         For each k in -2..2, on the row as an equality WITHOUT a pair (only
///         the row-bound test judges it -- the shape lower-level presolve
///         leaves trento1's UB in) and as the inequality on the side of k
///         WITH its row pair and dual = 1, the test asserts
///             row-bound verdict == pair verdict in solutionFeasible
///                               == verifyComplementarityInOriginalSpace
///                               == (|k| <= 1).
///         The same is asserted for a column pair whose reference bound is
///         1e10, and (release builds) for the MIP-start path: HighsMipSolver's
///         constructor handed plain-double row values.  The repair-LP
///         recompute in transformNewIntegerFeasibleSolution is not reached
///         here.  On the pre-fix code the |k| = 1 rows fail the first
///         equality and the |k| = 2 rows the second.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "Highs.h"
#include "mip/HighsMipSolver.h"

namespace {

const double kBound = 1e10;
const double kHalfUlp = std::ldexp(1.0, -20);  // ulp(1e10) = 2^-19
const int kNumBig = 1000;                      // 1000 * 1e7 = 1e10
const int kNumTail = 4;                        // up to 2 ulps either way
int g_failures = 0;

void expect(bool cond, const std::string& what) {
  if (!cond) {
    ++g_failures;
    std::printf("FAIL: %s\n", what.c_str());
  }
}

// One row over kNumBig big columns, kNumTail half-ulp columns and a dual
// column `lam` that is not in the row.  Without a pair the row is the
// equality [b, b]; with one it is (-inf, b] with an at_upper pair, or
// [b, inf) with a lower-side pair when `lower_side`.
HighsLp makeRowModel(bool with_pair, bool lower_side) {
  HighsLp lp;
  const int n = kNumBig + kNumTail + 1;
  const int lam = n - 1;
  lp.num_col_ = n;
  lp.num_row_ = 1;
  lp.col_cost_.assign(n, 0.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  for (int j = kNumBig; j < kNumBig + kNumTail; ++j) lp.col_lower_[j] = -1.0;
  lp.col_upper_[lam] = kHighsInf;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = n;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_.assign(1, 0);  // HighsSparseMatrix starts as {0}
  for (int j = 0; j < n; ++j) {
    if (j != lam) {
      lp.a_matrix_.index_.push_back(0);
      lp.a_matrix_.value_.push_back(j < kNumBig ? 1e7 : kHalfUlp);
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  if (!with_pair) {
    lp.row_lower_ = {kBound};
    lp.row_upper_ = {kBound};
  } else if (!lower_side) {
    lp.row_lower_ = {-kHighsInf};
    lp.row_upper_ = {kBound};
    lp.bilevel_.row_pairs.push_back(
        {0, lam, /*at_upper=*/true, kBound});
  } else {
    lp.row_lower_ = {kBound};
    lp.row_upper_ = {kHighsInf};
    lp.bilevel_.row_pairs.push_back(
        {0, lam, /*at_upper=*/false, kBound});
  }
  return lp;
}

// x with compensated activity b + k ulp (2|k| tail columns at sign(k)).
std::vector<double> rowPoint(int k) {
  std::vector<double> x(kNumBig + kNumTail + 1, 0.0);
  for (int j = 0; j < kNumBig; ++j) x[j] = 1.0;
  for (int t = 0; t < 2 * std::abs(k); ++t)
    x[kNumBig + t] = k > 0 ? 1.0 : -1.0;
  x.back() = 1.0;  // dual = 1: only the residual side can satisfy the pair
  return x;
}

struct Verdicts {
  bool gate;          // solutionFeasible
  bool final_check;   // verifyComplementarityInOriginalSpace
  double row_violation;
  double compl_violation;
};

Verdicts judge(const HighsOptions& options, const HighsLp& lp,
               const std::vector<double>& x) {
  HighsCallback callback(nullptr);
  HighsSolution no_solution;
  HighsMipSolver mip(callback, options, lp, no_solution);
  Verdicts v;
  double bound_viol = 0, int_viol = 0;
  HighsCDouble obj = 0;
  v.gate = mip.solutionFeasible(&lp, x, nullptr, bound_viol, v.row_violation,
                                int_viol, v.compl_violation, obj);
  mip.solution_ = x;
  const bool unverified = mip.verifyComplementarityInOriginalSpace(true);
  v.final_check =
      !unverified && mip.complementarity_violation_ <=
                         options.mip_feasibility_tolerance;
  return v;
}

std::string label(const char* what, int k) {
  return std::string(what) + " at b " + (k < 0 ? "- " : "+ ") +
         std::to_string(std::abs(k)) + " ulp";
}

void rowPairCase(const HighsOptions& options, int k) {
  const std::vector<double> x = rowPoint(k);
  const bool expected = std::abs(k) <= 1;

  // The instrument is live: the compensated activity is b + k ulp exactly,
  // and a plain-double accumulation of the same row lands on b.
  {
    const HighsLp eq = makeRowModel(false, false);
    std::vector<double> quad;
    calculateRowValuesQuad(eq, x, quad);
    const double target = kBound + k * 2 * kHalfUlp;
    expect(quad[0] == target, label("compensated activity", k));
    double plain = 0.0;
    for (int j = 0; j < kNumBig + kNumTail; ++j)
      plain += (j < kNumBig ? 1e7 : kHalfUlp) * x[j];
    expect(plain == kBound, label("plain-double activity rounds to b", k));
  }

  // Row-bound test alone: the equality row with no pair.
  const Verdicts eq = judge(options, makeRowModel(false, false), x);
  expect(eq.gate == expected, label("row-bound test (equality row)", k));

  // The inequality on the side the point leaves slack (k < 0 under <= b,
  // k > 0 under >= b) and on the side it violates, each with its pair.
  for (const bool lower_side : {false, true}) {
    const Verdicts p = judge(options, makeRowModel(true, lower_side), x);
    const std::string side = lower_side ? " [>= row]" : " [<= row]";
    expect(p.gate == expected, label(("row pair gate" + side).c_str(), k));
    expect(p.final_check == expected,
           label(("row pair final check" + side).c_str(), k));
    expect(p.gate == p.final_check,
           label(("gate == final check" + side).c_str(), k));
    expect(p.gate == eq.gate,
           label(("row-pair == row-bound verdict" + side).c_str(), k));
    // The pair verdict on its own (on the side the point violates the
    // row-bound test rejects |k| = 2 as well).
    expect((p.compl_violation <= options.mip_feasibility_tolerance) ==
               expected,
           label(("row pair complementarity measure" + side).c_str(), k));
    // MIP-start path: the constructor judges a start passed with
    // plain-double row values (b for every k).  For a pair model it must
    // judge the same compensated activities as the gate and final check.
    // Release builds only: a debug constructor asserts that row_value matches
    // the column values, and this case passes inconsistent ones on purpose.
#ifdef NDEBUG
    {
      const HighsLp lp = makeRowModel(true, lower_side);
      HighsSolution start;
      start.col_value = x;
      start.row_value = {kBound};
      start.value_valid = true;
      HighsCallback callback(nullptr);
      HighsMipSolver mip(callback, options, lp, start);
      const double tol = options.mip_feasibility_tolerance;
      const bool start_ok = mip.row_violation_ <= tol &&
                            mip.complementarity_violation_ <= tol;
      expect(start_ok == expected,
             label(("MIP-start verdict" + side).c_str(), k));
    }
#endif
    if (!p.gate)
      std::printf("  k=%+d%s rejected: row viol %.4g, compl viol %.4g\n", k,
                  side.c_str(), p.row_violation, p.compl_violation);
  }
}

// Column pair at reference bound 1e10: s in [0, 1e10 + 1] with an at_upper
// pair (the +1 keeps the column-bound test out of the k = +2 verdict) against
// its column-bound twin s in [1e10, 1e10] with no pair.
void colPairCase(const HighsOptions& options, int k) {
  const bool expected = std::abs(k) <= 1;
  const double s = kBound + k * 2 * kHalfUlp;
  auto model = [](bool with_pair) {
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 0;
    lp.col_cost_ = {0.0, 0.0};
    lp.col_lower_ = {with_pair ? 0.0 : kBound, 0.0};
    lp.col_upper_ = {kBound + 1.0, kHighsInf};
    if (!with_pair) lp.col_upper_[0] = kBound;
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.num_col_ = 2;
    lp.a_matrix_.start_ = {0, 0, 0};
    if (with_pair)
      lp.bilevel_.pairs.push_back(
          {0, 1, /*at_upper=*/true, kBound});
    return lp;
  };
  const std::vector<double> x = {s, 1.0};
  const Verdicts bound = judge(options, model(false), x);
  const Verdicts pair = judge(options, model(true), x);
  expect(bound.gate == expected, label("column-bound test", k));
  expect(pair.gate == expected, label("column pair gate", k));
  expect(pair.final_check == pair.gate, label("column pair final check", k));
}

}  // namespace

int main() {
  HighsOptions options;
  options.output_flag = false;
  if (options.mip_feasibility_tolerance != 1e-6) {
    std::printf("FAIL: expected the default 1e-6 mip_feasibility_tolerance\n");
    return 1;
  }
  for (int k = -2; k <= 2; ++k) {
    rowPairCase(options, k);
    colPairCase(options, k);
  }
  if (g_failures) {
    std::printf("%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("all check-consistency cases passed\n");
  return 0;
}
