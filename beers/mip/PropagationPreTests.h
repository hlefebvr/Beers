/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/PropagationPreTests.h
 * @brief The per-entry pre-tests of row propagation that skip entries which
 * cannot yield an accepted bound change, shared by the forked
 * HighsDomain.cpp and the Beers domain members.
 */
#ifndef BEERS_MIP_PROPAGATION_PRE_TESTS_H_
#define BEERS_MIP_PROPAGATION_PRE_TESTS_H_

#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>

#include "beers/data/env_flag.hpp"
#include "lp_data/HConst.h"

namespace beers {
namespace mip {

// The range pre-test of propagateRowUpper/Lower.  With
// no infinite contribution, entry j of a row with slack S (rhs minus minimal
// activity for the upper side, maximal activity minus lhs for the lower side)
// can only move its column's bound by S / |a_j|, from the bound that gives
// its minimal (maximal) contribution towards the other one.  When that move
// is at least the column's whole range, the new bound lands on or beyond the
// opposite bound and adjustedUb / adjustedLb reject it: integral columns use
// the range ceil(ub) - floor(lb), which puts floor(bound + feastol) at or
// above ub (ceil(bound - feastol) at or below lb); continuous columns need the
// move to exceed epsilon as well, so the snap to the old bound cannot apply.
// The test runs in double on S and the range, with a margin of 1e-12 times
// the magnitudes involved -- three orders above every rounding step of the
// double / HighsCDouble paths (each at most a few 2^-52 relative) -- so it
// skips only entries the full computation would reject: the deductions, their
// order and every work counter are those of the full loop.
// BEERS_PROP_ROW_SKIP_SHADOW evaluates the test without skipping and counts
// the entries it would have skipped that the full computation accepts.
struct PropRowSkipShadow {
  std::atomic<int64_t> tests{0}, skips{0}, mismatches{0};
  ~PropRowSkipShadow() {
    fprintf(stderr,
            "[prop-row-skip-shadow] tests %lld would-skip %lld mismatches "
            "%lld\n",
            (long long)tests.load(), (long long)skips.load(),
            (long long)mismatches.load());
  }
};
// kOff marks a side that has no pre-test (more than one infinite
// contribution, or the other kind of side); the process-wide mode is kOn,
// or kShadow under BEERS_PROP_ROW_SKIP_SHADOW.
enum class PropRowSkip { kOff, kOn, kShadow };
inline PropRowSkip propRowSkipMode() {
  static const PropRowSkip mode =
      beers::util::beers_env_on("BEERS_PROP_ROW_SKIP_SHADOW", false)
          ? PropRowSkip::kShadow
          : PropRowSkip::kOn;
  return mode;
}
inline PropRowSkipShadow& propRowSkipShadow() {
  static PropRowSkipShadow shadow;
  return shadow;
}
constexpr double kPropRowSkipRel = 1e-12;
// True when entry (val, column bounds [lb, ub]) of a row with slack `slack`
// cannot yield an accepted bound change; `rowmargin` is kPropRowSkipRel
// times the magnitudes of the row side and its activity.
// The pre-test also applies adjustedUb / adjustedLb's relative-improvement
// rule for continuous columns with two finite bounds: a candidate bound is
// accepted only if it moves the bound by at least 30 % of the range ub - lb,
// and the move is slack / |a_j|.  A move above 0.7 (1 + 1e-9) of the range
// (on the margin-reduced slack, and above epsilon so the snap to the
// opposite bound cannot apply) leaves a relative improvement below
// 0.3 - 7e-10 and is rejected there.
constexpr double kPropRowSkipRelImprove = 0.7 * (1.0 + 1e-9);
inline bool propRowEntryCannotTighten(double val, double lb, double ub,
                                      bool integral, double slack,
                                      double rowmargin, double epsilon) {
  const double a = std::fabs(val);
  const double margin =
      rowmargin +
      kPropRowSkipRel * a * (std::fabs(lb) + std::fabs(ub) + 1.0);
  if (integral) {
    lb = std::floor(lb);
    ub = std::ceil(ub);
  }
  const double range = a * (ub - lb);  // +inf for an infinite bound
  if (!(range >= 0.0)) return false;   // inconsistent bounds or NaN
  const double s = slack - margin;
  if (!(s > a * epsilon)) return false;
  if (s >= range) return true;
  return !integral && range != kHighsInf &&
         s > kPropRowSkipRelImprove * range;
}

// The same kind of pre-test for a side with one infinite contribution, where only that entry can deduce: its column's
// bound on the side of the infinite contribution is infinite, so the
// candidate (side - finite activity) / a_j tightens the opposite bound.  An
// upper-bound candidate c is rejected by adjustedUb when c + 1000 feastol
// >= ub (continuous; lb is -inf, so no snap and no relative rule applies
// first) or floor(c + feastol) >= ub (integral), which c >= ceil(ub) -
// feastol guarantees; a lower-bound candidate symmetrically when c - 1000
// feastol <= lb, or ceil(c - feastol) <= lb, guaranteed by c <= floor(lb) +
// feastol.  c is evaluated in double from the renormalized activity; the
// margin of 1e-12 times |side| + |activity| (over |a_j|), |c|, the bound and
// 1 is orders above the rounding of that evaluation, of the HighsCDouble
// candidate and of the comparisons in adjustedUb / adjustedLb, so the test
// skips only candidates the full computation rejects.  The sole deduction a
// one-infinity side can make is therefore emitted exactly when it was
// before.  Shadowed by BEERS_PROP_ROW_SKIP_SHADOW like the range pre-test.
struct PropRowInfSkipShadow {
  std::atomic<int64_t> tests{0}, skips{0}, mismatches{0};
  ~PropRowInfSkipShadow() {
    fprintf(stderr,
            "[prop-row-inf-skip-shadow] tests %lld would-skip %lld "
            "mismatches %lld\n",
            (long long)tests.load(), (long long)skips.load(),
            (long long)mismatches.load());
  }
};
inline PropRowInfSkipShadow& propRowInfSkipShadow() {
  static PropRowInfSkipShadow shadow;
  return shadow;
}
// True when the infinite-contribution entry (val, [lb, ub]) of a side with
// right-hand side `side` and finite activity part `act` cannot yield an
// accepted bound change; `upper` selects the deduced bound (upper side and
// val > 0, or lower side and val < 0).
inline bool propRowInfEntryCannotTighten(bool upper, double side, double act,
                                         double val, double lb, double ub,
                                         bool integral, double feastol) {
  const double c = (side - act) / val;
  const double bound = upper ? ub : lb;
  if (std::fabs(bound) == kHighsInf) return false;
  const double margin =
      kPropRowSkipRel * ((std::fabs(side) + std::fabs(act)) / std::fabs(val) +
                         std::fabs(c) + std::fabs(bound) + 1.0);
  if (upper) {
    const double t =
        integral ? std::ceil(ub) - feastol : ub - 1000.0 * feastol;
    return c >= t + margin;
  }
  const double t =
      integral ? std::floor(lb) + feastol : lb + 1000.0 * feastol;
  return c <= t - margin;
}

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PROPAGATION_PRE_TESTS_H_
