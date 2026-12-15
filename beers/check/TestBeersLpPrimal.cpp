// Tests of the Beers LP primal simplex from any basis (Method::kPrimal:
// primal phase 1, then phase 2).
//
//  random   generated LPs (feasible, infeasible, unbounded; boxed,
//           one-sided, free and fixed columns and rows; degenerate and badly
//           scaled; both senses) solved cold by kPrimal from the slack basis,
//           cold from a random factorable basis, warm after bound edits, and
//           by kDual, against the native solver (dual and primal simplex):
//           status, objective at 1e-9 relative, an independent KKT check of
//           the exports and the basis, the Farkas ray of every Infeasible
//           answer and the primal ray of every Unbounded one, each checked
//           on the original data without the engine.  Iteration totals of
//           every method are printed.
//  targeted slack basis primal infeasible; a given infeasible basis; a
//           degenerate feasible point; free columns; equality rows; an
//           infeasible LP; an LP unbounded only after phase 1; the old
//           kPrimalIfFeasible behaviour; iteration limit, interrupt and the
//           engine's cap inside phase 1 with a continued solve.
//  large    a generated LP with a few thousand rows, cold kPrimal against
//           cold kDual.
//
// BEERS_TEST_LP_PRIMAL_TRIALS overrides the number of random trials.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "beers/util/feature_controls.h"
#include "Highs.h"
#include "beers/lp/DualSimplex.h"

using namespace beers::lp;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    std::cout << "FAIL: " << what << '\n';
  }
}

std::string fmt(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%.12g", v);
  return b;
}

const double inf = kLpInf;

// ---- models ------------------------------------------------------------------

struct Dense {
  int m = 0, n = 0;
  std::vector<double> a;  // row-major
  double& at(int i, int j) { return a[size_t(i) * size_t(n) + size_t(j)]; }
};

LpModel toModel(Dense& A, const std::vector<double>& c, const std::vector<double>& cl, const std::vector<double>& cu,
                const std::vector<double>& rl, const std::vector<double>& ru, bool maximize = false,
                double offset = 0) {
  LpModel md;
  md.num_col = A.n;
  md.num_row = A.m;
  md.sense = maximize ? LpSense::kMaximize : LpSense::kMinimize;
  md.offset = offset;
  md.col_cost = c;
  md.col_lower = cl;
  md.col_upper = cu;
  md.row_lower = rl;
  md.row_upper = ru;
  md.a_start.push_back(0);
  for (int j = 0; j < A.n; ++j) {
    for (int i = 0; i < A.m; ++i)
      if (A.at(i, j) != 0) {
        md.a_index.push_back(i);
        md.a_value.push_back(A.at(i, j));
      }
    md.a_start.push_back(LpIndex(md.a_index.size()));
  }
  return md;
}

// ---- the native reference ----------------------------------------------------------

struct Native {
  HighsModelStatus status = HighsModelStatus::kNotset;
  double objective = 0;
  int64_t iterations = 0;
};

Native nativeSolve(const LpModel& md, bool primal) {
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("solver", "simplex");
  h.setOptionValue("simplex_strategy", primal ? 4 : 1);
  h.setOptionValue("threads", 1);
  HighsLp lp;
  lp.num_col_ = md.num_col;
  lp.num_row_ = md.num_row;
  lp.sense_ = md.sense == LpSense::kMaximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  lp.offset_ = md.offset;
  lp.col_cost_ = md.col_cost;
  lp.col_lower_ = md.col_lower;
  lp.col_upper_ = md.col_upper;
  lp.row_lower_ = md.row_lower;
  lp.row_upper_ = md.row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = md.num_col;
  lp.a_matrix_.num_row_ = md.num_row;
  lp.a_matrix_.start_.assign(md.a_start.begin(), md.a_start.end());
  lp.a_matrix_.index_.assign(md.a_index.begin(), md.a_index.end());
  lp.a_matrix_.value_ = md.a_value;
  h.passModel(lp);
  h.run();
  Native r;
  r.status = h.getModelStatus();
  r.objective = h.getInfo().objective_function_value;
  r.iterations = h.getInfo().simplex_iteration_count;
  return r;
}

// ---- independent checks on the original data ----------------------------------------

constexpr double kU = 1.1102230246251565e-16;

// Primal and dual feasibility of the exports and the basis in original
// units, at 1e-7 beyond the rounding of each quantity; the basis has m
// basics, nonbasics sit at the bound their status names, basics have a zero
// reduced cost.  Returns "" when clean.
std::string kktCheck(const LpModel& md, const DualSimplex& ds, double* objective) {
  std::vector<double> x, s, y, d;
  ds.getColValues(x);
  ds.getRowValues(s);
  ds.getRowDuals(y);
  ds.getColDuals(d);
  LpBasis b;
  ds.getBasis(b);
  const int n = md.num_col, m = md.num_row;
  const double sg = md.sense == LpSense::kMaximize ? -1.0 : 1.0;  // to the minimisation sense
  const double tol = 1e-7;
  if (int(b.col_status.size()) != n || int(b.row_status.size()) != m) return "basis size";
  int basics = 0;
  std::vector<long double> act(size_t(m), 0.0L);
  std::vector<double> actAbs(size_t(m), 0.0);
  std::vector<int> rowNnz(size_t(m), 0);
  long double obj = md.offset;
  auto atBound = [&](LpBasisStatus st, double v, double l, double u) {
    if (st == LpBasisStatus::kLower) return l > -inf && v == l;
    if (st == LpBasisStatus::kUpper) return u < inf && v == u;
    if (st == LpBasisStatus::kZero) return v == 0;
    return true;
  };
  for (int j = 0; j < n; ++j) {
    const double xj = x[size_t(j)], l = md.col_lower[size_t(j)], u = md.col_upper[size_t(j)];
    obj += static_cast<long double>(md.col_cost[size_t(j)]) * xj;
    long double dj = md.col_cost[size_t(j)];
    double mag = std::fabs(md.col_cost[size_t(j)]);
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
      const size_t i = size_t(md.a_index[size_t(e)]);
      const double a = md.a_value[size_t(e)];
      act[i] += static_cast<long double>(a) * xj;
      actAbs[i] += std::fabs(a * xj);
      ++rowNnz[i];
      dj -= static_cast<long double>(a) * y[i];
      mag += std::fabs(a * y[i]);
    }
    const double allow = double(md.a_start[size_t(j) + 1] - md.a_start[size_t(j)] + 64) * kU * mag;
    if (std::fabs(double(dj) - d[size_t(j)]) > allow + tol * (1 + std::fabs(double(dj))))
      return "col " + std::to_string(j) + " reduced cost export " + fmt(d[size_t(j)]) + " vs " + fmt(double(dj));
    if (xj < l - tol || xj > u + tol) return "col " + std::to_string(j) + " value " + fmt(xj) + " outside";
    const LpBasisStatus st = b.col_status[size_t(j)];
    if (!atBound(st, xj, l, u)) return "col " + std::to_string(j) + " nonbasic off its bound";
    const double dm = sg * double(dj);
    double viol = 0;
    if (st == LpBasisStatus::kBasic) {
      ++basics;
      viol = std::fabs(dm);
    } else if (l == u) {
    } else if (st == LpBasisStatus::kLower) {
      viol = -dm;
    } else if (st == LpBasisStatus::kUpper) {
      viol = dm;
    } else {
      viol = std::fabs(dm);
    }
    if (viol > tol + allow) return "col " + std::to_string(j) + " dual infeasible " + fmt(viol);
  }
  for (int i = 0; i < m; ++i) {
    const double a = double(act[size_t(i)]);
    const double allow = double(rowNnz[size_t(i)] + 64) * kU * actAbs[size_t(i)];
    const double l = md.row_lower[size_t(i)], u = md.row_upper[size_t(i)];
    if (std::fabs(a - s[size_t(i)]) > allow + 1e-9 * (1 + std::fabs(a))) return "row " + std::to_string(i) + " activity";
    if (a < l - tol - allow || a > u + tol + allow) return "row " + std::to_string(i) + " activity outside " + fmt(a);
    const LpBasisStatus st = b.row_status[size_t(i)];
    const double yi = sg * y[size_t(i)];
    double viol = 0;
    if (st == LpBasisStatus::kBasic) {
      ++basics;
      viol = std::fabs(yi);
    } else if (l == u) {
    } else if (st == LpBasisStatus::kLower) {
      viol = -yi;
    } else if (st == LpBasisStatus::kUpper) {
      viol = yi;
    } else {
      viol = std::fabs(yi);
    }
    if (viol > tol) return "row " + std::to_string(i) + " dual infeasible " + fmt(viol);
  }
  if (basics != m) return "basis has " + std::to_string(basics) + " basics, m = " + std::to_string(m);
  if (objective) *objective = double(obj);
  return "";
}

// The exported Farkas ray w proves min over the column box of w^T A x >
// max over the row box of w^T s with every bound relaxed by 1e-7 (the
// rounding of every sum charged).  "" when proven.
std::string farkasCheck(const LpModel& md, const DualSimplex& ds) {
  LpSparseVector ray;
  if (!ds.farkasRay(ray)) return "no ray";
  std::vector<double> w(size_t(md.num_row), 0.0);
  for (LpIndex k = 0; k < ray.count; ++k) w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
  long double lhs = 0, rhs = 0;
  double err = 0, absSum = 0;
  for (int j = 0; j < md.num_col; ++j) {
    long double z = 0;
    double zabs = 0;
    const LpIndex b0 = md.a_start[size_t(j)], b1 = md.a_start[size_t(j) + 1];
    for (LpIndex e = b0; e < b1; ++e) {
      const double wi = w[size_t(md.a_index[size_t(e)])];
      z += static_cast<long double>(wi) * md.a_value[size_t(e)];
      zabs += std::fabs(wi * md.a_value[size_t(e)]);
    }
    const double zd = double(z);
    if (zd == 0) continue;
    const double tau = 2.0 * double(b1 - b0 + 1) * kU * zabs;
    const double bnd = zd > 0 ? md.col_lower[size_t(j)] : md.col_upper[size_t(j)];
    if (std::isinf(bnd)) {
      if (std::fabs(zd) <= tau) continue;
      return "col " + std::to_string(j) + " on an infinite side";
    }
    lhs += static_cast<long double>(zd) * bnd;
    err += (tau + 2 * kU * std::fabs(zd)) * std::fabs(bnd);
    absSum += std::fabs(zd);
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double wi = w[size_t(i)];
    if (wi == 0) continue;
    const double bnd = wi > 0 ? md.row_upper[size_t(i)] : md.row_lower[size_t(i)];
    if (std::isinf(bnd)) return "row " + std::to_string(i) + " on an infinite side";
    rhs += static_cast<long double>(wi) * bnd;
    err += 2 * kU * std::fabs(wi * bnd);
    absSum += std::fabs(wi);
  }
  const double margin = double(lhs - rhs) - err - 1e-7 * absSum;
  if (!(margin > 0)) return "margin " + fmt(margin);
  return "";
}

// The exported point is feasible and the exported primal ray moves every
// structural and every row activity towards an infinite bound (rows bounded
// on both sides: activity change zero up to rounding) and improves the
// objective in the model's sense.  "" when certified.
std::string unboundedCheck(const LpModel& md, const DualSimplex& ds) {
  std::vector<double> r;
  if (!ds.primalRay(r) || int(r.size()) != md.num_col) return "no primal ray";
  std::vector<double> x;
  ds.getColValues(x);
  long double cr = 0;
  double crAbs = 0;
  std::vector<long double> ar(size_t(md.num_row), 0.0L);
  std::vector<double> arAbs(size_t(md.num_row), 0.0), act(size_t(md.num_row), 0.0);
  for (int j = 0; j < md.num_col; ++j) {
    const double rj = r[size_t(j)], xj = x[size_t(j)];
    if (xj < md.col_lower[size_t(j)] - 1e-7 || xj > md.col_upper[size_t(j)] + 1e-7) return "point outside";
    if ((rj > 0 && md.col_upper[size_t(j)] < inf) || (rj < 0 && md.col_lower[size_t(j)] > -inf))
      return "col " + std::to_string(j) + " blocked";
    cr += static_cast<long double>(md.col_cost[size_t(j)]) * rj;
    crAbs += std::fabs(md.col_cost[size_t(j)] * rj);
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
      const size_t i = size_t(md.a_index[size_t(e)]);
      ar[i] += static_cast<long double>(md.a_value[size_t(e)]) * rj;
      arAbs[i] += std::fabs(md.a_value[size_t(e)] * rj);
      act[i] += md.a_value[size_t(e)] * xj;
    }
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double a = double(ar[size_t(i)]);
    const double noise = 1e-13 * arAbs[size_t(i)];
    if (act[size_t(i)] < md.row_lower[size_t(i)] - 1e-6 || act[size_t(i)] > md.row_upper[size_t(i)] + 1e-6)
      return "row " + std::to_string(i) + " point outside";
    if ((a > noise && md.row_upper[size_t(i)] < inf) || (a < -noise && md.row_lower[size_t(i)] > -inf))
      return "row " + std::to_string(i) + " blocked";
  }
  const double c = double(cr) * (md.sense == LpSense::kMaximize ? -1.0 : 1.0);
  if (!(c < -1e-12 * crAbs)) return "ray not improving";
  return "";
}

// ---- running one engine solve against the reference -------------------------------------

struct Tally {
  int lps = 0, optimal = 0, infeasible = 0, unbounded = 0, declined = 0, unprovenUnbounded = 0, toleranceBetter = 0;
  int64_t itPrimalSlack = 0, itPrimalBasis = 0, itPrimalWarm = 0, itDual = 0, itNativeDual = 0, itNativePrimal = 0;
  int64_t phase1Runs = 0, phase1Iterations = 0;
};

bool sameValue(double a, double b, double rel) {
  if (std::isinf(a) || std::isinf(b)) return a == b;
  return std::fabs(a - b) <= rel * std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
}

// Expected status from the native solves (kUnboundedOrInfeasible: either
// certified answer is accepted).
enum class Expect { kOptimal, kInfeasible, kUnbounded, kEither, kUnknown };

Expect expected(const Native& d, const Native& p) {
  auto one = [](HighsModelStatus s) {
    switch (s) {
      case HighsModelStatus::kOptimal:
        return Expect::kOptimal;
      case HighsModelStatus::kInfeasible:
        return Expect::kInfeasible;
      case HighsModelStatus::kUnbounded:
        return Expect::kUnbounded;
      case HighsModelStatus::kUnboundedOrInfeasible:
        return Expect::kEither;
      default:
        return Expect::kUnknown;
    }
  };
  const Expect a = one(d.status), b = one(p.status);
  if (a == b) return a;
  // One native method failed (solve error, limit): the other one decides.
  if (a == Expect::kUnknown) return b;
  if (b == Expect::kUnknown) return a;
  if (a == Expect::kEither && (b == Expect::kInfeasible || b == Expect::kUnbounded)) return b;
  if (b == Expect::kEither && (a == Expect::kInfeasible || a == Expect::kUnbounded)) return a;
  return Expect::kUnknown;
}

// Checks one engine result against the reference: the status, the
// objective, and the certificate of the status.  Returns the status.
Status checkAnswer(const std::string& tag, const LpModel& md, const DualSimplex& ds, const Result& r,
                   const Native& ref, Expect want, Tally& t) {
  if (r.status == Status::kUnreliable && r.reason == Decline::kUnprovenUnbounded &&
      (want == Expect::kUnbounded || want == Expect::kEither)) {
    // Primal phase 2 certifies a ray in exact arithmetic only; a ray with
    // rounding residues on its rows is declined (counted, not a failure).
    ++t.unprovenUnbounded;
    return r.status;
  }
  if (r.status == Status::kUnreliable) {
    ++t.declined;
    check(false, tag + ": declined (" + declineName(r.reason) + "), native status " +
                     std::to_string(int(ref.status)) + " objective " + fmt(ref.objective) + ", it " +
                     std::to_string(r.iterations));
    return r.status;
  }
  switch (want) {
    case Expect::kOptimal:
      check(r.status == Status::kOptimal, tag + ": status " + statusName(r.status) + ", native optimal");
      break;
    case Expect::kInfeasible:
      check(r.status == Status::kInfeasible, tag + ": status " + statusName(r.status) + ", native infeasible");
      break;
    case Expect::kUnbounded:
      check(r.status == Status::kUnbounded, tag + ": status " + statusName(r.status) + ", native unbounded");
      break;
    case Expect::kEither:
      check(r.status == Status::kInfeasible || r.status == Status::kUnbounded,
            tag + ": status " + statusName(r.status) + ", native unbounded or infeasible");
      break;
    case Expect::kUnknown:
      break;
  }
  if (r.status == Status::kOptimal) {
    double obj = 0;
    const std::string why = kktCheck(md, ds, &obj);
    check(why.empty(), tag + ": KKT " + why);
    if (why.empty())
      check(sameValue(r.objective, obj, 1e-9), tag + ": objective export " + fmt(r.objective) + " vs " + fmt(obj));
    // A point feasible within 1e-7 in original units (the engine's
    // contract; the native solver applies its tolerance to the scaled LP)
    // can be better than the native optimum on badly scaled rows: KKT
    // clean and better in the model's sense is counted, not failed.
    const double better = (md.sense == LpSense::kMaximize ? 1.0 : -1.0) * (r.objective - ref.objective);
    if (want == Expect::kOptimal && !sameValue(r.objective, ref.objective, 1e-9) && why.empty() && better > 0) {
      ++t.toleranceBetter;
      std::cout << tag << ": objective " << fmt(r.objective) << " better than native " << fmt(ref.objective)
                << " (feasible within 1e-7 in original units)\n";
    } else if (want == Expect::kOptimal) {
      check(sameValue(r.objective, ref.objective, 1e-9),
            tag + ": objective " + fmt(r.objective) + " vs native " + fmt(ref.objective));
    }
  } else if (r.status == Status::kInfeasible) {
    check(r.hasRay, tag + ": Infeasible without a ray");
    const std::string why = farkasCheck(md, ds);
    check(why.empty(), tag + ": Farkas ray " + why);
  } else if (r.status == Status::kUnbounded) {
    const std::string why = unboundedCheck(md, ds);
    check(why.empty(), tag + ": primal ray " + why);
  }
  return r.status;
}

// ---- generated LPs ----------------------------------------------------------------------

struct Gen {
  LpModel md;
  std::string kind;
};

// m x n with entries of density dens; a point x0 inside the column box
// makes the rows feasible unless infeasible is asked (then a combination of
// two rows is bounded away from what they allow).  degenerate: small
// integer data, rhs at the activity of x0 (many active rows at x0);
// scaled: rows and columns scaled by powers of ten; unbounded: some
// columns unbounded in their improving direction.
Gen generate(std::mt19937& rng, int trial) {
  std::uniform_real_distribution<double> U(0, 1);
  Gen g;
  const int m = 2 + int(U(rng) * 14);
  const int n = 2 + int(U(rng) * 18);
  const double dens = 0.25 + 0.6 * U(rng);
  const int shape = trial % 6;  // 0 plain, 1 degenerate, 2 scaled, 3 infeasible, 4 unbounded, 5 mixed
  const bool degenerate = shape == 1 || (shape == 5 && U(rng) < 0.5);
  const bool scaled = shape == 2 || (shape == 5 && U(rng) < 0.5);
  const bool infeasible = shape == 3;
  const bool unbounded = shape == 4;
  const bool maximize = U(rng) < 0.5;
  g.kind = std::string(degenerate ? "degenerate " : "") + (scaled ? "scaled " : "") +
           (infeasible ? "infeasible " : "") + (unbounded ? "unbounded " : "") + (maximize ? "max" : "min");
  std::vector<double> rs(size_t(m), 1.0), cs(size_t(n), 1.0);
  if (scaled) {
    for (double& v : rs) v = std::pow(10.0, std::floor(U(rng) * 9) - 4);
    for (double& v : cs) v = std::pow(10.0, std::floor(U(rng) * 7) - 3);
  }
  Dense A{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  for (int i = 0; i < m; ++i) {
    bool any = false;
    for (int j = 0; j < n; ++j)
      if (U(rng) < dens) {
        // Integer data for the unbounded class: the engine certifies a ray
        // in exact arithmetic, which a ray with rounding residues on its
        // rows fails.
        const double v = degenerate || unbounded ? std::round(U(rng) * 6 - 3) : std::round(U(rng) * 20 - 10) + U(rng);
        A.at(i, j) = v * rs[size_t(i)] * cs[size_t(j)];
        any = any || v != 0;
      }
    if (!any) A.at(i, int(U(rng) * n)) = rs[size_t(i)] * cs[size_t(int(U(rng) * n) % n)];
  }
  std::vector<double> x0(static_cast<size_t>(n)), c(static_cast<size_t>(n)), cl(static_cast<size_t>(n)), cu(static_cast<size_t>(n));
  const double sgn = maximize ? -1.0 : 1.0;  // "improving" means decreasing sgn * c^T x
  for (int j = 0; j < n; ++j) {
    const double sc = 1.0 / cs[size_t(j)];
    const double kind = U(rng);
    double cj = (degenerate ? std::round(U(rng) * 4 - 2) : std::round(U(rng) * 20 - 10)) * cs[size_t(j)];
    double v = (degenerate ? std::round(U(rng) * 3) : U(rng) * 4) * sc;
    if (kind < 0.4) {  // boxed
      cl[size_t(j)] = degenerate ? 0 : -std::round(U(rng) * 2) * sc;
      cu[size_t(j)] = cl[size_t(j)] + std::ceil(1 + U(rng) * 4) * sc;
      v = std::min(std::max(v, cl[size_t(j)]), cu[size_t(j)]);
    } else if (kind < 0.6) {  // lower only
      cl[size_t(j)] = 0;
      cu[size_t(j)] = inf;
      if (!unbounded) cj = sgn * (std::fabs(cj) + cs[size_t(j)]);
    } else if (kind < 0.72) {  // upper only
      cl[size_t(j)] = -inf;
      cu[size_t(j)] = 5 * sc;
      v = std::min(v, cu[size_t(j)]);
      if (!unbounded) cj = -sgn * (std::fabs(cj) + cs[size_t(j)]);
    } else if (kind < 0.84) {  // fixed
      cl[size_t(j)] = cu[size_t(j)] = v;
    } else {  // free
      cl[size_t(j)] = -inf;
      cu[size_t(j)] = inf;
      if (!unbounded) cj = 0;
    }
    x0[size_t(j)] = v;
    c[size_t(j)] = cj;
  }
  std::vector<double> rl(static_cast<size_t>(m)), ru(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) {
    double act = 0;
    for (int j = 0; j < n; ++j) act += A.at(i, j) * x0[size_t(j)];
    const double kind = U(rng);
    // Offsets keep the slack basis primal infeasible on many rows (the
    // activity of x0 is away from 0 and the rows' bounds exclude 0).
    const double slack = degenerate ? 0.0 : (0.5 + U(rng) * 3) * rs[size_t(i)];
    if (kind < 0.3) {
      rl[size_t(i)] = -inf;
      ru[size_t(i)] = act + slack;
    } else if (kind < 0.55) {
      rl[size_t(i)] = act - slack;
      ru[size_t(i)] = inf;
    } else if (kind < 0.75 && !unbounded) {
      rl[size_t(i)] = ru[size_t(i)] = act;
    } else if (kind < 0.75) {
      rl[size_t(i)] = act - slack;
      ru[size_t(i)] = inf;
    } else if (kind < 0.95) {
      rl[size_t(i)] = act - slack;
      ru[size_t(i)] = act + slack + rs[size_t(i)];
    } else {
      rl[size_t(i)] = -inf;
      ru[size_t(i)] = inf;
    }
  }
  if (infeasible && m >= 2) {
    // Row 0 + row 1 (both made two-sided at x0's activity) appended with a
    // bound the two rows cannot reach together.
    Dense B{m + 1, n, std::vector<double>(size_t(m + 1) * size_t(n), 0.0)};
    for (int i = 0; i < m; ++i)
      for (int j = 0; j < n; ++j) B.at(i, j) = A.at(i, j);
    double act = 0, scale = 0;
    for (int j = 0; j < n; ++j) {
      B.at(m, j) = A.at(0, j) + A.at(1, j);
      act += B.at(m, j) * x0[size_t(j)];
      scale = std::max(scale, std::fabs(B.at(m, j)));
    }
    for (int i = 0; i < 2; ++i) {
      double a = 0;
      for (int j = 0; j < n; ++j) a += A.at(i, j) * x0[size_t(j)];
      rl[size_t(i)] = a - rs[size_t(i)];
      ru[size_t(i)] = a + rs[size_t(i)];
    }
    const double gap = 3 * (rs[0] + rs[1]) + 1e-3 * scale;
    rl.push_back(act + gap);
    ru.push_back(U(rng) < 0.5 ? inf : act + 2 * gap);
    if (scale == 0) {
      // Rows 0 and 1 cancel: any positive bound on the zero row.
      rl.back() = 1;
      ru.back() = inf;
    }
    A = B;
  }
  g.md = toModel(A, c, cl, cu, rl, ru, maximize, std::round(U(rng) * 10));
  return g;
}

// A basis with the statuses of a random set of m variables basic (the
// engine repairs a singular choice by slacks), the rest at a bound.
LpBasis randomBasis(std::mt19937& rng, const LpModel& md) {
  std::uniform_real_distribution<double> U(0, 1);
  const int n = md.num_col, m = md.num_row;
  LpBasis b;
  b.valid = true;
  b.col_status.assign(size_t(n), LpBasisStatus::kLower);
  b.row_status.assign(size_t(m), LpBasisStatus::kLower);
  std::vector<int> vars(size_t(n + m));
  for (int v = 0; v < n + m; ++v) vars[size_t(v)] = v;
  std::shuffle(vars.begin(), vars.end(), rng);
  for (int k = 0; k < n + m; ++k) {
    const int v = vars[size_t(k)];
    const double l = v < n ? md.col_lower[size_t(v)] : md.row_lower[size_t(v - n)];
    const double u = v < n ? md.col_upper[size_t(v)] : md.row_upper[size_t(v - n)];
    LpBasisStatus st;
    if (k < m)
      st = LpBasisStatus::kBasic;
    else if (l > -inf && (u >= inf || U(rng) < 0.5))
      st = LpBasisStatus::kLower;
    else if (u < inf)
      st = LpBasisStatus::kUpper;
    else
      st = LpBasisStatus::kZero;
    if (v < n)
      b.col_status[size_t(v)] = st;
    else
      b.row_status[size_t(v - n)] = st;
  }
  return b;
}

void testRandom(Tally& t) {
  int trials = 240;
  if (const char* e = std::getenv("BEERS_TEST_LP_PRIMAL_TRIALS")) trials = std::max(1, std::atoi(e));
  std::uniform_real_distribution<double> U(0, 1);
  int infeasibleStarts = 0;
  for (int trial = 0; trial < trials; ++trial) {
    std::mt19937 rng(20261120u + 7919u * uint32_t(trial));
    if (const char* only = std::getenv("BEERS_TEST_LP_PRIMAL_ONLY"))
      if (std::atoi(only) != trial) continue;
    Gen g = generate(rng, trial);
    if (std::getenv("BEERS_TEST_LP_PRIMAL_ONLY")) {
        const LpModel& d = g.md;
        for (int j = 0; j < d.num_col; ++j) {
          std::printf("col %d c=%.17g [%.17g, %.17g]:", j, d.col_cost[j], d.col_lower[j], d.col_upper[j]);
          for (LpIndex e = d.a_start[j]; e < d.a_start[j + 1]; ++e) std::printf(" (%d %.17g)", d.a_index[e], d.a_value[e]);
          std::printf("\n");
        }
        for (int i = 0; i < d.num_row; ++i) std::printf("row %d [%.17g, %.17g]\n", i, d.row_lower[i], d.row_upper[i]);
      }
    const LpModel& md = g.md;
    const std::string tag = "random " + std::to_string(trial) + " (" + g.kind + ")";
    const Native nd = nativeSolve(md, false), np = nativeSolve(md, true);
    const Expect want = expected(nd, np);
    if (std::getenv("BEERS_TEST_LP_PRIMAL_ONLY"))
      std::printf("native: dual status %d obj %.17g it %lld; primal status %d obj %.17g it %lld\n", int(nd.status),
                  nd.objective, (long long)nd.iterations, int(np.status), np.objective, (long long)np.iterations);
    check(want != Expect::kUnknown, tag + ": native dual and primal disagree (" +
                                        std::to_string(int(nd.status)) + ", " + std::to_string(int(np.status)) + ")");
    ++t.lps;
    t.itNativeDual += nd.iterations;
    t.itNativePrimal += np.iterations;
    // Cold kPrimal from the slack basis.
    DualSimplex ds;
    check(ds.load(md), tag + ": load");
    Request pr;
    pr.method = Method::kPrimal;
    const int64_t runs0 = ds.counters().primalPhase1Runs, it0 = ds.counters().primalPhase1Iterations;
    const Result r = ds.solveFromBasis(LpBasis(), pr);
    infeasibleStarts += ds.counters().primalPhase1Runs > runs0;
    t.phase1Runs += ds.counters().primalPhase1Runs - runs0;
    t.phase1Iterations += ds.counters().primalPhase1Iterations - it0;
    t.itPrimalSlack += r.iterations;
    const Status st = checkAnswer(tag + " primal slack", md, ds, r, nd, want, t);
    t.optimal += st == Status::kOptimal;
    t.infeasible += st == Status::kInfeasible;
    t.unbounded += st == Status::kUnbounded;
    // Cold kDual for the iteration comparison and the status.
    {
      DualSimplex dd;
      dd.load(md);
      Request dq;
      dq.method = Method::kDual;
      const Result rd = dd.solveFromBasis(LpBasis(), dq);
      t.itDual += rd.iterations;
      // The dual path has no Unbounded answer (it declines instead).
      if (want != Expect::kUnbounded && want != Expect::kEither)
        checkAnswer(tag + " dual slack", md, dd, rd, nd, want, t);
    }
    // Cold kPrimal from a random basis.
    {
      DualSimplex db;
      db.load(md);
      const Result rb = db.solveFromBasis(randomBasis(rng, md), pr);
      if (std::getenv("BEERS_TEST_LP_PRIMAL_ONLY")) {
        const Counters& c = db.counters();
        std::printf("random basis: status %s it %lld p1runs %lld p1it %lld p2runs %lld p2it %lld unproven %lld rejected %lld absClaims %lld absRefused %lld infeasChecks %lld\n",
                    statusName(rb.status), (long long)rb.iterations, (long long)c.primalPhase1Runs, (long long)c.primalPhase1Iterations,
                    (long long)c.primalRuns, (long long)c.primalPhase2Iterations, (long long)c.unprovenRows, (long long)c.rejectedRows,
                    (long long)c.absoluteClaims, (long long)c.absoluteRefused, (long long)c.infeasibleChecks);
      }
      t.itPrimalBasis += rb.iterations;
      checkAnswer(tag + " primal random basis", md, db, rb, nd, want, t);
    }
    // Warm kPrimal after bound edits from the optimum (or from whatever the
    // first solve ended with): the edited LP against its own reference.
    if (st == Status::kOptimal && md.num_row > 0) {
      LpModel e = md;
      Edits ed;
      std::vector<double> x;
      ds.getRowValues(x);
      for (int i = 0; i < md.num_row; ++i) {
        if (U(rng) > 0.4) continue;
        // Shift the row bounds past the current activity (keeps the
        // shape; makes the current point primal infeasible).
        const double w = 0.5 + std::fabs(x[size_t(i)]) * 0.1 + 1e-3;
        if (e.row_lower[size_t(i)] > -inf) e.row_lower[size_t(i)] += w;
        if (e.row_upper[size_t(i)] < inf) e.row_upper[size_t(i)] += w;
        ed.rows.push_back({i, e.row_lower[size_t(i)], e.row_upper[size_t(i)]});
      }
      if (!ed.rows.empty()) {
        const Native ed1 = nativeSolve(e, false), ep1 = nativeSolve(e, true);
        const Expect ew = expected(ed1, ep1);
        const Result rw = ds.solve(ed, pr);
        t.itPrimalWarm += rw.iterations;
        checkAnswer(tag + " primal warm edits", e, ds, rw, ed1, ew, t);
      }
    }
  }
  std::cout << "random: lps=" << t.lps << " optimal=" << t.optimal << " infeasible=" << t.infeasible
            << " unbounded=" << t.unbounded << " declined=" << t.declined
            << " unbounded declined unproven (all solves)=" << t.unprovenUnbounded
            << " better than native within tolerance (all solves)=" << t.toleranceBetter
            << " slack starts primal infeasible=" << infeasibleStarts << '\n';
  std::cout << "random iterations: primal(slack)=" << t.itPrimalSlack << " primal(random basis)=" << t.itPrimalBasis
            << " primal(warm edits)=" << t.itPrimalWarm << " dual(slack)=" << t.itDual
            << " native dual=" << t.itNativeDual << " native primal=" << t.itNativePrimal
            << " phase1 runs=" << t.phase1Runs << " phase1 iterations=" << t.phase1Iterations << '\n';
  check(t.infeasible > 0 && t.unbounded > 0 && t.optimal > 0, "random: every status class present");
  check(infeasibleStarts * 2 > t.lps, "random: most slack starts primal infeasible");
}

// ---- targeted cases -----------------------------------------------------------------------

struct Hand {
  LpModel md;
  Native ref;
  Expect want;
};

Hand hand(Dense A, std::vector<double> c, std::vector<double> cl, std::vector<double> cu, std::vector<double> rl,
          std::vector<double> ru, bool maximize = false) {
  Hand h;
  h.md = toModel(A, c, cl, cu, rl, ru, maximize);
  h.ref = nativeSolve(h.md, false);
  h.want = expected(h.ref, nativeSolve(h.md, true));
  return h;
}

// Solves h cold by kPrimal from basis (invalid: slack) and checks it; true
// phase-1 ran.
Result solveHand(const std::string& tag, const Hand& h, const LpBasis& basis, DualSimplex& ds, bool expectPhase1) {
  Tally t;
  check(ds.load(h.md), tag + ": load");
  Request pr;
  pr.method = Method::kPrimal;
  const int64_t runs0 = ds.counters().primalPhase1Runs;
  const Result r = ds.solveFromBasis(basis, pr);
  checkAnswer(tag, h.md, ds, r, h.ref, h.want, t);
  if (expectPhase1) check(ds.counters().primalPhase1Runs > runs0, tag + ": primal phase 1 did not run");
  std::cout << tag << ": " << statusName(r.status) << " obj=" << fmt(r.objective) << " it=" << r.iterations
            << " phase1 it=" << ds.counters().primalPhase1Iterations << " native=" << fmt(h.ref.objective) << '\n';
  return r;
}

void testTargeted() {
  // Slack basis primal infeasible: x1 + x2 >= 2, x1 - x2 = 0.5, x <= 3.
  {
    Dense A{2, 2, {1, 1, 1, -1}};
    const Hand h = hand(A, {1, 2}, {0, 0}, {3, 3}, {2, 0.5}, {inf, 0.5});
    DualSimplex ds;
    solveHand("slack infeasible", h, LpBasis(), ds, true);
  }
  // A given primal infeasible basis (structurals basic, a vertex outside
  // the box).
  {
    Dense A{3, 3, {1, 2, 0, 0, 1, 1, 1, 0, 3}};
    const Hand h = hand(A, {-1, -1, -1}, {0, 0, 0}, {4, 4, 4}, {-inf, -inf, -inf}, {4, 3, 1});
    LpBasis b;
    b.valid = true;
    b.col_status.assign(3, LpBasisStatus::kBasic);
    b.row_status.assign(3, LpBasisStatus::kUpper);  // B^{-1} rhs has a negative entry
    DualSimplex ds;
    solveHand("given infeasible basis", h, b, ds, true);
  }
  // Phase 1 ends at a degenerate point: the feasible set is the single
  // point (1, 1), four rows active in two dimensions.
  {
    Dense A{4, 2, {1, 1, 1, -1, 1, 0, 0, 1}};
    const Hand h = hand(A, {1, -1}, {-inf, -inf}, {inf, inf}, {2, 0, -inf, -inf}, {inf, inf, 1, 1});
    DualSimplex ds;
    const Result r = solveHand("degenerate end", h, LpBasis(), ds, true);
    check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-12, "degenerate end: optimum 0");
  }
  // Free columns, slack basis infeasible.
  {
    Dense A{3, 3, {1, 1, 0, 0, 1, 1, 1, 0, 1}};
    const Hand h = hand(A, {1, 1, 1}, {-inf, -inf, -inf}, {inf, inf, inf}, {2, 3, 4}, {inf, inf, inf});
    DualSimplex ds;
    solveHand("free columns", h, LpBasis(), ds, true);
  }
  // Equality rows (fixed logicals), a fixed column.
  {
    Dense A{3, 4, {1, 1, 1, 0, 1, -1, 0, 1, 0, 1, 2, 1}};
    const Hand h = hand(A, {2, 3, 1, -1}, {0, 0, 1, 0}, {10, 10, 1, 10}, {5, 1, 7}, {5, 1, 7});
    DualSimplex ds;
    solveHand("equality rows", h, LpBasis(), ds, true);
  }
  // Infeasible: x1 + x2 >= 5 with x <= 2; the ray is phase 1's.
  {
    Dense A{2, 2, {1, 1, 1, -1}};
    const Hand h = hand(A, {1, 1}, {0, 0}, {2, 2}, {5, -1}, {inf, 1});
    DualSimplex ds;
    const int64_t c0 = ds.counters().primalPhase1Infeasible;
    const Result r = solveHand("infeasible", h, LpBasis(), ds, true);
    check(r.status == Status::kInfeasible && ds.counters().primalPhase1Infeasible > c0,
          "infeasible: claimed by primal phase 1");
  }
  // Infeasible with equalities and free columns (the ray leans on rows
  // only).
  {
    Dense A{3, 2, {1, 1, 1, -1, 2, 0}};
    const Hand h = hand(A, {1, 0}, {-inf, -inf}, {inf, inf}, {2, 0, 3}, {2, 0, 3});
    DualSimplex ds;
    solveHand("infeasible equalities", h, LpBasis(), ds, true);
  }
  // Unbounded only after phase 1: x1 - x2 >= 3 (slack basis infeasible),
  // min -x1 - x2 with x >= 0: feasible, then the ray (1, 1).
  {
    Dense A{2, 2, {1, -1, 1, 2}};
    const Hand h = hand(A, {-1, -1}, {0, 0}, {inf, inf}, {3, 1}, {inf, inf});
    DualSimplex ds;
    const Result r = solveHand("unbounded after phase 1", h, LpBasis(), ds, true);
    check(r.status == Status::kUnbounded, "unbounded after phase 1: status");
  }
  // The same LP maximised: max x1 + x2 (unbounded) and max -x1 (optimal).
  {
    Dense A{2, 2, {1, -1, 1, 2}};
    const Hand h = hand(A, {-1, 0}, {0, 0}, {inf, inf}, {3, 1}, {inf, inf}, true);
    DualSimplex ds;
    solveHand("maximise after phase 1", h, LpBasis(), ds, true);
  }
  // kPrimalIfFeasible keeps the dual path from an infeasible start.
  {
    Dense A{2, 2, {1, 1, 1, -1}};
    const Hand h = hand(A, {1, 2}, {0, 0}, {3, 3}, {2, 0.5}, {inf, 0.5});
    LpBasis b;
    b.valid = true;
    b.col_status.assign(2, LpBasisStatus::kLower);
    b.row_status.assign(2, LpBasisStatus::kBasic);
    DualSimplex ds;
    ds.load(h.md);
    Request q;
    q.method = Method::kPrimalIfFeasible;
    const Result r = ds.solveFromBasis(b, q);
    Tally t;
    checkAnswer("if-feasible", h.md, ds, r, h.ref, h.want, t);
    check(ds.counters().primalPhase1Runs == 0 && ds.counters().primalColdInfeasible == 1,
          "if-feasible: the dual path answered");
  }
}

// gas11 (check/instances, unbounded, costs up to 2e10) solved by kPrimal
// from the slack basis in the configuration of an engine that answers alone
// (the solver object's, whose dual path gives up on gas11 and hands it to
// this primal solve).  Primal phase 2 meets an unblocked improving ray whose
// float residues on equality rows are not zero (a row 0.01953125 r_a -
// 1.25 r_q = 0 with r_a = 64 computed as 63.999999999999815); one
// refinement step of B^{-1} a_q leaves residues within the rounding bound
// of their rows, and the recovery chain's tolerance claim answers
// Unbounded (proof "tolerance").  Controls: without the tolerance claim,
// or without the recovery chain, the solve stays Unreliable.
void testGas11() {
  Highs h;
  h.setOptionValue("output_flag", false);
  if (h.readModel(std::string(BEERS_CHECK_LP_DIR) + "/gas11.mps") == HighsStatus::kError) {
    check(false, "gas11: read");
    return;
  }
  const HighsLp& lp = h.getLp();
  LpModel md;
  md.num_col = LpIndex(lp.num_col_);
  md.num_row = LpIndex(lp.num_row_);
  md.sense = lp.sense_ == ObjSense::kMaximize ? LpSense::kMaximize : LpSense::kMinimize;
  md.offset = lp.offset_;
  md.col_cost = lp.col_cost_;
  md.col_lower = lp.col_lower_;
  md.col_upper = lp.col_upper_;
  md.row_lower = lp.row_lower_;
  md.row_upper = lp.row_upper_;
  md.a_start.assign(lp.a_matrix_.start_.begin(), lp.a_matrix_.start_.end());
  md.a_index.assign(lp.a_matrix_.index_.begin(), lp.a_matrix_.index_.begin() + md.a_start.back());
  md.a_value.assign(lp.a_matrix_.value_.begin(), lp.a_matrix_.value_.begin() + md.a_start.back());
  for (int arm = 0; arm < 3; ++arm) {
    const std::string tag = arm == 0 ? "gas11" : arm == 1 ? "gas11 without the tolerance claim" : "gas11 without recovery";
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    ds.config().recoverDeclines = arm != 2;
    ds.config().toleranceClaim = arm != 1;
    check(ds.load(md), tag + ": load");
    Request req;
    req.method = Method::kPrimal;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    std::cout << tag << ": " << statusName(r.status) << " (" << declineName(r.reason) << ", " << proofName(r.proof)
              << ") it=" << r.iterations << '\n';
    if (arm == 0) {
      check(r.status == Status::kUnbounded, tag + ": status " + statusName(r.status) + ", unbounded");
      check(std::string(proofName(r.proof)) == "tolerance", tag + ": proof " + proofName(r.proof));
      check(r.recovery == Recovery::kStandalone, tag + ": not the chain's claim");
      // The ray on the original data: unblocked, improving, residues below
      // 1e-13 of their rows' magnitude.
      const std::string why = unboundedCheck(md, ds);
      check(why.empty(), tag + ": primal ray " + why);
    } else {
      check(r.status == Status::kUnreliable && r.reason == Decline::kUnprovenUnbounded,
            tag + ": " + statusName(r.status) + " (" + declineName(r.reason) + "), unproven unbounded");
      std::vector<double> ray;
      check(!ds.primalRay(ray), tag + ": ray exported");
    }
  }
}

// An LP whose phase 1 needs many iterations from the slack basis: m rows
// with lower bounds above the slack basis' activity.
LpModel longPhase1(int m, int n, uint32_t seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> U(0, 1);
  Dense A{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  std::vector<double> x0(static_cast<size_t>(n)), c(static_cast<size_t>(n)), cl(size_t(n), 0.0), cu(size_t(n), 10.0);
  for (int j = 0; j < n; ++j) {
    x0[size_t(j)] = 1 + 8 * U(rng);
    c[size_t(j)] = std::round(U(rng) * 10) - 3;
  }
  std::vector<double> rl(static_cast<size_t>(m)), ru(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) {
    double act = 0;
    for (int j = 0; j < n; ++j)
      if (U(rng) < 0.3) {
        A.at(i, j) = 1 + std::round(U(rng) * 5);
        act += A.at(i, j) * x0[size_t(j)];
      }
    rl[size_t(i)] = act - 1;
    ru[size_t(i)] = U(rng) < 0.3 ? act - 1 : inf;
  }
  return toModel(A, c, cl, cu, rl, ru);
}

void testLimits() {
  const LpModel md = longPhase1(60, 40, 7);
  const Native ref = nativeSolve(md, false);
  check(ref.status == HighsModelStatus::kOptimal, "limits: reference optimal");
  Request pr;
  pr.method = Method::kPrimal;
  // Iteration limit inside phase 1, then the continued solve.
  for (int lim : {1, 5, 17}) {
    const std::string tag = "phase 1 limit " + std::to_string(lim);
    DualSimplex ds;
    ds.load(md);
    Request q = pr;
    q.iterationLimit = lim;
    const Result r = ds.solveFromBasis(LpBasis(), q);
    check(r.status == Status::kIterationLimit && r.iterations == lim && !r.internalCap,
          tag + ": status " + statusName(r.status) + " it=" + std::to_string(r.iterations));
    check(ds.counters().primalPhase1Iterations == lim, tag + ": inside phase 1");
    check(ds.hasState(), tag + ": a valid state");
    double pinf = 0, dinf = 0;
    ds.infeasibilities(ds.state(), pinf, dinf);
    check(pinf > 0, tag + ": still primal infeasible");
    if (r.objectiveIsBound) check(r.objective <= ref.objective + 1e-9 * (1 + std::fabs(ref.objective)), tag + ": bound");
    const Result c = ds.solve(Edits(), pr);
    check(c.status == Status::kOptimal && sameValue(c.objective, ref.objective, 1e-9),
          tag + ": continued " + statusName(c.status) + " " + fmt(c.objective) + " vs " + fmt(ref.objective));
    check(kktCheck(md, ds, nullptr).empty(), tag + ": continued KKT");
    // A dual continuation from the limit state as well.
    DualSimplex dd;
    dd.load(md);
    dd.solveFromBasis(LpBasis(), q);
    Request dq;
    dq.method = Method::kDual;
    const Result cd = dd.solve(Edits(), dq);
    check(cd.status == Status::kOptimal && sameValue(cd.objective, ref.objective, 1e-9),
          tag + ": dual continuation " + statusName(cd.status));
  }
  // Interrupt (read every 16 iterations of the run).
  {
    DualSimplex ds;
    ds.load(md);
    std::atomic<bool> stop{true};
    Request q = pr;
    q.interrupt = &stop;
    const Result r = ds.solveFromBasis(LpBasis(), q);
    check(r.status == Status::kInterrupted && ds.counters().primalPhase1Iterations > 0,
          std::string("phase 1 interrupt: status ") + statusName(r.status));
    const Result c = ds.solve(Edits(), pr);
    check(c.status == Status::kOptimal && sameValue(c.objective, ref.objective, 1e-9),
          std::string("phase 1 interrupt: continued ") + statusName(c.status));
  }
  // The engine's own cap inside phase 1.
  {
    DualSimplex ds;
    ds.load(md);
    ds.testHooks().iterationCap = 3;
    const Result r = ds.solveFromBasis(LpBasis(), pr);
    check(r.status == Status::kIterationLimit && r.internalCap && ds.counters().primalPhase1Iterations == 3,
          std::string("phase 1 cap: status ") + statusName(r.status));
    ds.testHooks().iterationCap = -1;
    const Result c = ds.solve(Edits(), pr);
    check(c.status == Status::kOptimal && sameValue(c.objective, ref.objective, 1e-9),
          std::string("phase 1 cap: continued ") + statusName(c.status));
  }
  // Iteration counts on this LP.
  {
    DualSimplex a, b;
    a.load(md);
    b.load(md);
    Request dq;
    dq.method = Method::kDual;
    const Result ra = a.solveFromBasis(LpBasis(), pr), rb = b.solveFromBasis(LpBasis(), dq);
    const Native np = nativeSolve(md, true);
    std::cout << "long phase 1 (60 x 40): primal it=" << ra.iterations
              << " (phase 1 " << a.counters().primalPhase1Iterations << ") dual it=" << rb.iterations
              << " native dual=" << ref.iterations << " native primal=" << np.iterations << '\n';
    check(ra.status == Status::kOptimal && sameValue(ra.objective, ref.objective, 1e-9), "long phase 1: primal");
  }
}

// A few thousand rows: cold kPrimal against cold kDual.
void testLarge() {
  const int m = 3000, n = 4000;
  std::mt19937 rng(99);
  std::uniform_real_distribution<double> U(0, 1);
  LpModel md;
  md.num_col = n;
  md.num_row = m;
  std::vector<double> x0(static_cast<size_t>(n));
  md.col_cost.resize(static_cast<size_t>(n));
  md.col_lower.resize(static_cast<size_t>(n));
  md.col_upper.resize(static_cast<size_t>(n));
  for (int j = 0; j < n; ++j) {
    const double k = U(rng);
    md.col_lower[size_t(j)] = k < 0.1 ? -inf : 0.0;
    md.col_upper[size_t(j)] = k < 0.8 ? 1 + std::round(U(rng) * 9) : inf;
    x0[size_t(j)] = md.col_lower[size_t(j)] > -inf ? std::min(md.col_upper[size_t(j)], 4 * U(rng)) : 2 * U(rng) - 1;
    md.col_cost[size_t(j)] = std::round(U(rng) * 20 - 10);
    if (md.col_upper[size_t(j)] >= inf) md.col_cost[size_t(j)] = std::fabs(md.col_cost[size_t(j)]) + 1;
    if (md.col_lower[size_t(j)] <= -inf) {
      md.col_upper[size_t(j)] = 10;
      md.col_cost[size_t(j)] = -std::fabs(md.col_cost[size_t(j)]) - 1;
    }
  }
  std::vector<std::vector<std::pair<int, double>>> cols(static_cast<size_t>(n));
  std::vector<double> act(size_t(m), 0.0);
  for (int i = 0; i < m; ++i) {
    const int k = 3 + int(U(rng) * 6);
    for (int t = 0; t < k; ++t) {
      const int j = int(U(rng) * n);
      const double a = std::round(U(rng) * 10 - 5) + 0.5;
      cols[size_t(j)].push_back({i, a});
      act[size_t(i)] += a * x0[size_t(j)];
    }
  }
  md.a_start.push_back(0);
  for (int j = 0; j < n; ++j) {
    std::sort(cols[size_t(j)].begin(), cols[size_t(j)].end());
    int last = -1;
    for (const auto& e : cols[size_t(j)]) {
      if (e.first == last) {
        md.a_value.back() += e.second;
        continue;
      }
      md.a_index.push_back(e.first);
      md.a_value.push_back(e.second);
      last = e.first;
    }
    md.a_start.push_back(LpIndex(md.a_index.size()));
  }
  // Recompute the activities from the merged matrix.
  std::fill(act.begin(), act.end(), 0.0);
  for (int j = 0; j < n; ++j)
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
      act[size_t(md.a_index[size_t(e)])] += md.a_value[size_t(e)] * x0[size_t(j)];
  md.row_lower.resize(static_cast<size_t>(m));
  md.row_upper.resize(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) {
    const double k = U(rng);
    if (k < 0.3) {
      md.row_lower[size_t(i)] = md.row_upper[size_t(i)] = act[size_t(i)];
    } else if (k < 0.7) {
      md.row_lower[size_t(i)] = act[size_t(i)] - U(rng);
      md.row_upper[size_t(i)] = inf;
    } else {
      md.row_lower[size_t(i)] = -inf;
      md.row_upper[size_t(i)] = act[size_t(i)] + U(rng);
    }
  }
  const Native ref = nativeSolve(md, false);
  DualSimplex a, b;
  a.load(md);
  b.load(md);
  Request pr, dq;
  pr.method = Method::kPrimal;
  dq.method = Method::kDual;
  const Result ra = a.solveFromBasis(LpBasis(), pr);
  const Result rb = b.solveFromBasis(LpBasis(), dq);
  const Native np = nativeSolve(md, true);
  std::cout << "large " << m << " x " << n << ": primal " << statusName(ra.status) << " obj=" << fmt(ra.objective)
            << " it=" << ra.iterations << " (phase 1 " << a.counters().primalPhase1Iterations << ", runs "
            << a.counters().primalPhase1Runs << ", recomputes " << a.counters().primalPhase1Recomputes
            << ") dual " << statusName(rb.status) << " obj=" << fmt(rb.objective) << " it=" << rb.iterations
            << " native dual=" << fmt(ref.objective) << " it=" << ref.iterations << " native primal it=" << np.iterations
            << '\n';
  check(ref.status == HighsModelStatus::kOptimal, "large: reference optimal");
  check(ra.status == Status::kOptimal && rb.status == Status::kOptimal, "large: both optimal");
  check(sameValue(ra.objective, rb.objective, 1e-9), "large: primal and dual objectives agree");
  check(sameValue(ra.objective, ref.objective, 1e-9), "large: primal objective agrees with native");
  check(kktCheck(md, a, nullptr).empty(), "large: KKT of the primal answer " + kktCheck(md, a, nullptr));
  check(a.counters().primalPhase1Runs > 0, "large: phase 1 ran");
}

}  // namespace

int main() {
  // The built-in simplex is this test's reference (its solver objects'
  // own answers, clocks and clean-ups): every option set of the process
  // selects it, the routes above it are those of beers-lp as configured.
  beers::core::set_simplex_solver_process_default("highs");
  std::cout.setf(std::ios::unitbuf);
  Tally t;
  testTargeted();
  testGas11();
  testLimits();
  testRandom(t);
  testLarge();
  std::cout << "checks=" << g_checks << " failures=" << g_failures << '\n';
  return g_failures ? 1 : 0;
}
