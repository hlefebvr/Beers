// -----------------------------------------------------------------------------
/// @file
/// @brief  The fork's two native dual-simplex gates (audit item 6):
///         HBS_EKK_PROOF_BASIC_NOISE (HEkk::proofOfPrimalInfeasibility) and
///         HBS_EKK_OBJBOUND_SAMESTATE (HEkkDual::reachedExactObjectiveBound).
///
///         Both knobs are read once per process, so ctest registers this
///         binary three times (default, each knob 0) and the expectations
///         below follow the environment.  Proof cases build a bare HEkk on a
///         hand-made LP and basis, factor it, and pass hand-made multipliers:
///         a noisy ray of an infeasible LP (accepted only with the gate, and
///         only through the refined ray) and rays that must be REFUSED in
///         every configuration -- among them two that a plain "drop the
///         noise-sized basic entries" rule would have accepted (a feasible
///         LP, and a large finite bound).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "lp_data/HighsCallback.h"
#include "simplex/HEkk.h"
#include "util/HVector.h"
#include "util/HighsNodeLpTiming.h"

namespace {
using hbs_test::check;

bool envOn(const char* name) {
  const char* v = std::getenv(name);
  return !v || std::atoi(v) != 0;
}

// Two rows, three columns; column-wise.
HighsLp makeLp(const std::vector<double>& col_lower,
               const std::vector<double>& col_upper,
               const std::vector<double>& row_lower,
               const std::vector<double>& row_upper,
               const std::vector<std::vector<double>>& cols) {
  HighsLp lp;
  lp.num_col_ = HighsInt(cols.size());
  lp.num_row_ = HighsInt(row_lower.size());
  lp.col_cost_.assign(lp.num_col_, 0.0);
  lp.col_lower_ = col_lower;
  lp.col_upper_ = col_upper;
  lp.row_lower_ = row_lower;
  lp.row_upper_ = row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0};
  for (const auto& c : cols) {
    for (HighsInt r = 0; r < lp.num_row_; ++r)
      if (c[r] != 0) {
        lp.a_matrix_.index_.push_back(r);
        lp.a_matrix_.value_.push_back(c[r]);
      }
    lp.a_matrix_.start_.push_back(HighsInt(lp.a_matrix_.index_.size()));
  }
  return lp;
}

// A factored bare HEkk on `lp` with the given basis (unscaled).
struct EkkFixture {
  HighsOptions options;
  HighsTimer timer;
  HighsCallback callback{nullptr};
  HEkk ekk;
  bool ok = false;
  EkkFixture(const HighsLp& lp, const HighsBasis& basis) {
    Highs settings;
    settings.setOptionValue("output_flag", false);
    options = settings.getOptions();
    ekk.setPointers(&callback, &options, &timer);
    ekk.lp_ = lp;
    ok = ekk.setBasis(basis) == HighsStatus::kOk &&
         ekk.initialiseSimplexLpBasisAndFactor(true) == HighsStatus::kOk &&
         ekk.status_.has_invert;
  }
  // Basis position of variable var (column j, or num_col + row i).
  HighsInt position(HighsInt var) const {
    for (HighsInt p = 0; p < ekk.lp_.num_row_; ++p)
      if (ekk.basis_.basicIndex_[p] == var) return p;
    return -1;
  }
  // e_p^T B^-1 from a fresh BTRAN.
  std::vector<double> ray(HighsInt p) {
    HVector v;
    v.setup(ekk.lp_.num_row_);
    v.clear();
    v.count = 1;
    v.index[0] = p;
    v.array[p] = 1.0;
    ekk.btran(v, 1.0);
    std::vector<double> y(ekk.lp_.num_row_);
    for (HighsInt i = 0; i < ekk.lp_.num_row_; ++i) y[i] = v.array[i];
    return y;
  }
  bool prove(const std::vector<double>& y, HighsInt move_out, HighsInt p) {
    HVector v;
    v.setup(ekk.lp_.num_row_);
    v.clear();
    for (HighsInt i = 0; i < ekk.lp_.num_row_; ++i)
      if (y[i] != 0) {
        v.array[i] = y[i];
        v.index[v.count++] = i;
      }
    return ekk.proofOfPrimalInfeasibility(v, move_out, p);
  }
};

// The plain drop rule (the gate as first committed in 8ac723ae0): ignore
// every basic, non-leaving entry with |v| <= 1e-9 max(1, max|v|), whatever
// its bound, and apply the reference criterion to the rest.  An oracle for
// "this ray would have been accepted without the verification".
bool plainDropAccepts(const HighsLp& lp, const HEkk& ekk,
                      const std::vector<double>& y, HighsInt move_out,
                      HighsInt p) {
  const double small = 1e-9, tol = 1e-7;
  std::vector<double> w(lp.num_row_, 0.0);
  double lower = 0;
  for (HighsInt i = 0; i < lp.num_row_; ++i) {
    w[i] = y[i] * move_out;
    if (w[i] > 0 && std::isinf(lp.row_lower_[i])) w[i] = 0;
    if (w[i] < 0 && std::isinf(lp.row_upper_[i])) w[i] = 0;
    lower += w[i] > 0 ? w[i] * lp.row_lower_[i]
                      : w[i] < 0 ? w[i] * lp.row_upper_[i] : 0.0;
  }
  std::vector<double> r(lp.num_col_, 0.0);
  double rmax = 0;
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    for (HighsInt k = lp.a_matrix_.start_[j]; k < lp.a_matrix_.start_[j + 1];
         ++k)
      r[j] += w[lp.a_matrix_.index_[k]] * lp.a_matrix_.value_[k];
    rmax = std::max(rmax, std::fabs(r[j]));
  }
  const double noise = small * std::max(1.0, rmax);
  const HighsInt leaving = ekk.basis_.basicIndex_[p];
  double upper = 0, inf = 0;
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    if (r[j] == 0) continue;
    if (!ekk.basis_.nonbasicFlag_[j] && j != leaving &&
        std::fabs(r[j]) <= noise)
      continue;
    const double b = r[j] > 0 ? lp.col_upper_[j] : lp.col_lower_[j];
    if (std::isinf(b))
      inf += std::fabs(r[j]);
    else
      upper += r[j] * b;
  }
  return inf <= small && lower - upper > tol;
}

HighsBasis basisOf(const std::vector<HighsBasisStatus>& col,
                   const std::vector<HighsBasisStatus>& row) {
  HighsBasis b;
  b.valid = true;
  b.col_status = col;
  b.row_status = row;
  return b;
}

HighsModelStatus solveStatus(const HighsLp& lp) {
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("threads", 1);
  h.passModel(lp);
  h.run();
  const HighsModelStatus st = h.getModelStatus();
  h.resetGlobalScheduler(true);
  return st;
}

const double kInf = kHighsInf;
const auto kB = HighsBasisStatus::kBasic;
const auto kU = HighsBasisStatus::kUpper;
const auto kL = HighsBasisStatus::kLower;

void proofCases(bool gate) {
  // (1) Infeasible LP, noisy ray.  r0: 1000 x1 + 1000 x2 >= 3000 with
  // x1, x2 in [0, 1]; r1: x0 + x1 <= 5, x0 free.  Basis {x0, r0's logical},
  // the logical leaves.  The exact ray e_0 proves infeasibility (gap 1000);
  // -1e-8 on r1 puts -1e-8 on the basic free x0 (noise-sized: <= 1e-9 x
  // 1000), which refutes the proof by the reference criterion.
  {
    const HighsLp lp = makeLp({-kInf, 0, 0}, {kInf, 1, 1}, {3000, -kInf},
                              {kInf, 5}, {{0, 1}, {1000, 1}, {1000, 0}});
    check(solveStatus(lp) == HighsModelStatus::kInfeasible,
          "case 1 LP is infeasible");
    EkkFixture f(lp, basisOf({kB, kU, kU}, {kB, kU}));
    check(f.ok, "case 1 basis factored");
    const HighsInt p = f.position(lp.num_col_ + 0);
    check(p >= 0, "case 1 leaving logical is basic");
    std::vector<double> y = f.ray(p);
    check(f.prove(y, 1, p), "case 1 exact ray proves in every configuration");
    y[1] += -1e-8;
    const HighsInt v0 = f.ekk.proof_noise_verified_;
    const bool proved = f.prove(y, 1, p);
    check(proved == gate,
          gate ? "case 1 noisy ray accepted through the refined ray"
               : "case 1 noisy ray refused without the gate");
    check(f.ekk.proof_noise_verified_ == v0 + (gate ? 1 : 0),
          "case 1 verification counter");
    // A larger basic entry (1e-5 > 1e-9 x 1000) is not noise: refused.
    y[1] += -1e-5;
    const HighsInt r0 = f.ekk.proof_noise_refused_;
    check(!f.prove(y, 1, p), "case 1b non-noise basic entry refused");
    check(f.ekk.proof_noise_refused_ == r0 &&
              f.ekk.proof_noise_verified_ == v0 + (gate ? 1 : 0),
          "case 1b refused before any verification");
  }
  // (2) FEASIBLE LP, wrong ray that only the noise drop makes a proof.
  // r0: 1e-6 x0 + 1e4 x1 >= 2e4 (x0 >= 0, x1 in [0, 1]) is satisfied by
  // x0 >= 1e10; r1: x1 + x2 <= 5.  Basis {x0, r1's logical}, r1's logical
  // leaves (its exact ray e_1 proves nothing).  The passed multipliers e_0
  // give 1e-6 x0 + 1e4 x1 >= 2e4, gap 1e4 over x1 alone, with 1e-6 on the
  // basic x0 that is unbounded above: the plain drop would accept it.
  {
    const HighsLp lp = makeLp({0, 0, 0}, {kInf, 1, 10}, {2e4, -kInf},
                              {kInf, 5}, {{1e-6, 0}, {1e4, 1}, {0, 1}});
    check(solveStatus(lp) == HighsModelStatus::kOptimal,
          "case 2 LP is feasible");
    EkkFixture f(lp, basisOf({kB, kU, kL}, {kL, kB}));
    check(f.ok, "case 2 basis factored");
    const HighsInt p = f.position(lp.num_col_ + 1);
    check(p >= 0 && f.position(0) >= 0, "case 2 basis positions");
    const std::vector<double> y = {1.0, 0.0};
    check(plainDropAccepts(lp, f.ekk, y, 1, p),
          "case 2 the plain drop rule would accept this ray");
    const HighsInt r0 = f.ekk.proof_noise_refused_;
    check(!f.prove(y, 1, p), "case 2 wrong ray REFUSED");
    check(f.ekk.proof_noise_refused_ == r0 + (gate ? 1 : 0),
          gate ? "case 2 refused by the refined ray"
               : "case 2 refused by the reference criterion");
    check(f.ekk.proof_noise_verified_ == 0, "case 2 nothing verified");
  }
  // (3) Large FINITE bound: as case 1 but x0 >= -1e12.  The noise entry
  // -1e-8 on x0 now takes x0's finite lower bound: -1e-8 x -1e12 = +1e4 in
  // the implied upper bound, so this ray proves nothing (gap 1000 - 1e4).
  // Finite entries are never set aside (the plain drop would accept).
  {
    const HighsLp lp = makeLp({-1e12, 0, 0}, {kInf, 1, 1}, {3000, -kInf},
                              {kInf, 5}, {{0, 1}, {1000, 1}, {1000, 0}});
    EkkFixture f(lp, basisOf({kB, kU, kU}, {kB, kU}));
    check(f.ok, "case 3 basis factored");
    const HighsInt p = f.position(lp.num_col_ + 0);
    std::vector<double> y = f.ray(p);
    y[1] += -1e-8;
    check(plainDropAccepts(lp, f.ekk, y, 1, p),
          "case 3 the plain drop rule would accept this ray");
    check(!f.prove(y, 1, p), "case 3 finite-bound noise REFUSED");
    check(f.ekk.proof_noise_verified_ == 0 && f.ekk.proof_noise_refused_ == 0,
          "case 3 never reaches the verification");
  }
  // (4) Badly scaled rows (1e6 and 1e-3): the refined ray still certifies.
  // r0: 1e6 x1 + 1e6 x2 >= 3e6; r1: 1e-3 x0 + x1 <= 5, x0 free.
  {
    const HighsLp lp = makeLp({-kInf, 0, 0}, {kInf, 1, 1}, {3e6, -kInf},
                              {kInf, 5}, {{0, 1e-3}, {1e6, 1}, {1e6, 0}});
    EkkFixture f(lp, basisOf({kB, kU, kU}, {kB, kU}));
    check(f.ok, "case 4 basis factored");
    const HighsInt p = f.position(lp.num_col_ + 0);
    std::vector<double> y = f.ray(p);
    y[1] += -1e-4;  // x0 entry -1e-7 <= 1e-9 x 1e6
    check(f.prove(y, 1, p) == gate, "case 4 badly scaled noisy ray");
  }
  // (5) Rounding that refinement cannot remove.  Free x0 and x3 are basic
  // and sit in all three rows; r1 and r2 are equalities that force
  // x0 = x3 = 0, r0: a0 x0 + d0 x3 + 1e9 x1 + 1e9 x2 >= 3e9 with x1, x2 in
  // [0, 1]: infeasible.  The ray of r0's logical is (1, y1, y2) with y1, y2
  // from a 2 x 2 solve; the proof forms the x0 and x3 entries from three
  // products rounded to double, so they carry rounding of the 1e8..1e9
  // sized terms that no refinement removes.  The first coefficient taken
  // below makes that exceed 1e-9 absolute: the reference criterion refutes
  // the exact BTRAN ray.  The gap is 1e9, so a noise mass <= 1e-9 x gap
  // only excludes bounded-magnitude points, so it does not establish
  // infeasibility for these free columns: the proof must still be refused.
  {
    bool found = false;
    for (int k = 0; k < 256 && !found; ++k) {
      const double a0 = 1e9 / 3.0, d0 = 1e9 / 7.0;
      const double b1 = 0.7 + 1e-3 * k, b2 = 0.3, e1 = 0.11, e2 = 0.9;
      const HighsLp lp =
          makeLp({-kInf, 0, 0, -kInf}, {kInf, 1, 1, kInf}, {3e9, 0, 0},
                 {kInf, 0, 0},
                 {{a0, b1, b2}, {1e9, 0, 0}, {1e9, 0, 0}, {d0, e1, e2}});
      EkkFixture f(lp, basisOf({kB, kU, kU, kB}, {kB, kL, kL}));
      if (!f.ok) continue;
      const HighsInt p = f.position(lp.num_col_ + 0);
      const std::vector<double> y = f.ray(p);
      // As the proof forms them: products in double, their sum exact.
      const long double r0 = (long double)(y[0] * a0) +
                             (long double)(y[1] * b1) +
                             (long double)(y[2] * b2);
      const long double r3 = (long double)(y[0] * d0) +
                             (long double)(y[1] * e1) +
                             (long double)(y[2] * e2);
      const double mass = std::fabs((double)r0) + std::fabs((double)r3);
      if (mass <= 2e-9 || mass > 1e-6) continue;
      found = true;
      std::printf("case 5 b1 = %.17g, basic entries of the BTRAN ray %.3g %.3g\n",
                  b1, (double)r0, (double)r3);
      check(solveStatus(lp) == HighsModelStatus::kInfeasible,
            "case 5 LP is infeasible");
      const HighsInt v0 = f.ekk.proof_noise_verified_;
      const HighsInt refused0 = f.ekk.proof_noise_refused_;
      check(!f.prove(y, 1, p),
            "case 5 residual noise refused after refinement");
      check(f.ekk.proof_noise_verified_ == v0 &&
                f.ekk.proof_noise_refused_ == refused0 + (gate ? 1 : 0),
            "case 5 refusal counter");
    }
    check(found, "case 5 found coefficients whose rounding exceeds 1e-9");
  }
  // (6) An exactly FEASIBLE LP with large basic values.  This is the
  // adversarial control for the former relative noise-mass/gap allowance.
  // x1 = x2 = 0, and (x0, x3) = (2^31, 0) satisfies every row exactly:
  // multiplying a stored binary coefficient by 2^31 is an exact exponent
  // shift.  This feasibility oracle does not depend on a solver status.
  // Nevertheless, rounding in a genuine BTRAN ray and its refinement
  // left a positive apparent gap and basic infinite-bound noise.  The
  // relative-mass rule accepted it; the reference criterion refuses it.
  {
    const double a0 = 1e9 / 3.0, d0 = 1e9 / 7.0;
    const double b1 = 0.7 + 0.001 * 11, b2 = 0.3;
    const double e1 = 0.11, e2 = 0.9;
    const double magnitude = std::ldexp(1.0, 31);
    const HighsLp lp = makeLp(
        {-kInf, 0, 0, -kInf}, {kInf, 0, 0, kInf},
        {std::ldexp(a0, 31), std::ldexp(b1, 31), std::ldexp(b2, 31)},
        {kInf, std::ldexp(b1, 31), std::ldexp(b2, 31)},
        {{a0, b1, b2}, {1e9, 0, 0}, {1e9, 0, 0}, {d0, e1, e2}});
    check(magnitude == 2147483648.0 &&
              a0 * magnitude == lp.row_lower_[0] &&
              b1 * magnitude == lp.row_lower_[1] &&
              b2 * magnitude == lp.row_lower_[2],
          "case 6 independent exact power-of-two feasible point");
    EkkFixture f(lp, basisOf({kB, kU, kU, kB}, {kB, kL, kL}));
    check(f.ok, "case 6 basis factored");
    const HighsInt p = f.position(lp.num_col_);
    check(p >= 0, "case 6 leaving logical is basic");
    const std::vector<double> y = f.ray(p);
    const HighsInt v0 = f.ekk.proof_noise_verified_;
    check(!f.prove(y, 1, p), "case 6 feasible large-basic LP REFUSED");
    check(f.ekk.proof_noise_verified_ == v0,
          "case 6 no false verification");
  }
}

// HBS_EKK_OBJBOUND_SAMESTATE on e226 with a rebuild after every update, so
// that the bound check re-runs at an unchanged iteration count.  Correct
// statuses against an unbounded reference solve across a fresh solve, warm
// re-solves after bound / cost / row changes and a basis restore; the skip
// counter shows the gate fired (and stays zero when disabled).
void objboundCases(bool samestate) {
  const std::string model = HBS_E226_MPS;
  auto configure = [](Highs& h) {
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    h.setOptionValue("threads", 1);
    h.setOptionValue("solver", "simplex");
    h.setOptionValue("simplex_strategy", kSimplexStrategyDual);
    h.setOptionValue("simplex_update_limit", 1);
  };
  Highs ref;
  configure(ref);
  check(ref.readModel(model) == HighsStatus::kOk, "e226 read (reference)");
  Highs h;
  configure(h);
  check(h.readModel(model) == HighsStatus::kOk, "e226 read");
  HighsInt skips = 0, cutoffs = 0, optimals = 0;
  auto step = [&](const char* what, double delta) {
    ref.setOptionValue("objective_bound", kHighsInf);
    ref.run();
    check(ref.getModelStatus() == HighsModelStatus::kOptimal,
          std::string(what) + ": reference optimal");
    const double opt = ref.getInfo().objective_function_value;
    h.setOptionValue("objective_bound", opt + delta);
    HighsNodeLpTiming timing;
    const HighsInt skips0 = h.objectiveBoundSameStateSkips();
    {
      HighsNodeLpTimingScope scope(&timing);
      h.run();
    }
    skips += h.objectiveBoundSameStateSkips() - skips0;
    // Below the optimum the solve may stop at the bound (ObjectiveBound,
    // which the exact check must have confirmed) or, when its warm start is
    // already optimal, report Optimal; above it only Optimal is correct.
    const HighsModelStatus st = h.getModelStatus();
    if (delta < 0 && st == HighsModelStatus::kObjectiveBound) {
      check(timing.exact_objective_checks > 0,
            std::string(what) + ": cutoff confirmed by the exact check");
    } else {
      check(st == HighsModelStatus::kOptimal,
            std::string(what) + ": optimal");
      check(std::fabs(h.getInfo().objective_function_value - opt) <=
                1e-7 * (1 + std::fabs(opt)),
            std::string(what) + ": optimum matches the reference");
    }
    ++(st == HighsModelStatus::kObjectiveBound ? cutoffs : optimals);
  };
  step("fresh, bound below", -1e-3);
  step("bound above", 1e-3);
  step("bound below again", -1e-4);
  // Restore the logical basis and re-solve from it.
  check(h.setBasis() == HighsStatus::kOk, "logical basis restored");
  step("logical basis restored", -1e-3);
  // Cost change on both copies.
  for (Highs* m : {&ref, &h}) m->changeColCost(0, m->getLp().col_cost_[0] + 1);
  step("cost change", -1e-3);
  // Bound change.
  for (Highs* m : {&ref, &h}) m->changeColBounds(1, 0, 1e3);
  step("column bound change", -1e-3);
  // New row (a copy of row 0 shifted to be redundant), then removal.
  {
    const HighsLp& lp = h.getLp();
    std::vector<HighsInt> idx;
    std::vector<double> val;
    for (HighsInt j = 0; j < lp.num_col_; ++j)
      for (HighsInt k = lp.a_matrix_.start_[j]; k < lp.a_matrix_.start_[j + 1];
           ++k)
        if (lp.a_matrix_.index_[k] == 0) {
          idx.push_back(j);
          val.push_back(lp.a_matrix_.value_[k]);
        }
    for (Highs* m : {&ref, &h})
      m->addRow(-kHighsInf, kHighsInf, HighsInt(idx.size()), idx.data(),
                val.data());
  }
  step("row added", -1e-3);
  for (Highs* m : {&ref, &h}) m->deleteRows(m->getNumRow() - 1, m->getNumRow() - 1);
  step("row deleted", 1e-3);
  std::printf("objective-bound same-state skips: %d, cutoffs %d, optimal %d\n",
              int(skips), int(cutoffs), int(optimals));
  check(cutoffs > 0, "at least one solve stopped at the bound");
  check(samestate ? skips > 0 : skips == 0,
        samestate ? "same-state skip fired" : "same-state skip disabled");
  ref.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  const bool gate = envOn("HBS_EKK_PROOF_BASIC_NOISE");
  const bool samestate = envOn("HBS_EKK_OBJBOUND_SAMESTATE");
  std::printf("HBS_EKK_PROOF_BASIC_NOISE=%d HBS_EKK_OBJBOUND_SAMESTATE=%d\n",
              int(gate), int(samestate));
  proofCases(gate);
  objboundCases(samestate);
  if (hbs_test::failures) {
    std::fprintf(stderr, "%d failure(s)\n", hbs_test::failures);
    return 1;
  }
  std::printf("all passed\n");
  return 0;
}
