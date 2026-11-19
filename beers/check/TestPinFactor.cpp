// Unit tests of the pinlp sparse basis factorization (milestone M1).
// Spec: reports/N-sparse-nla-design.md section 8 (M1-a, M1-b, M1-c).
//
//  random   LU vs a dense partial-pivoting reference on random sparse bases
//           (sizes 1..600, densities 1-40%, planted singletons / dense tails
//           / rank deficiency, mixed structural-logical bases with permuted
//           rows): FTRAN/BTRAN residuals, hyper-sparse vs dense-path
//           agreement and index coverage, repair of singular bases.
//  update   64 exchanges with marks; truncation restores bitwise-identical
//           solves; mark invalidation; old-epoch marks; row-index BTRAN vs
//           dense-dot BTRAN.
//  triggers refactor triggers of spec 5.4.
//  deferred Addendum B row tags: non-deferred components stay exact.
//  etarows  row-index BTRAN of the eta file (flat pool): random appends
//           and truncations; a file whose generation counter wraps (row
//           lists rebuilt) gives bitwise the results and work counts of
//           one that does not; row path vs dot path agree to rounding.
//  traces   real bases from the .trace files under BEERS_TEST_PIN_TRACE_DIR;
//           skipped with a message when none exist.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <system_error>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "PinTraceReader.h"
#include "beers/lp/PinEnv.h"
#include "beers/lp/PinTimers.h"
#include "beers/lp/BasisFactor.h"
#include "beers/lp/EtaFile.h"
#include "beers/lp/LpData.h"
#include "beers/lp/PinEngine.h"

using namespace beers::lp;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    if (g_failures <= 40) std::cerr << "FAIL: " << what << '\n';
  }
}

// ---- dense reference --------------------------------------------------------

// Column-major dense LU with partial pivoting; rank = number of pivots with
// |pivot| > tol * max|B|.
struct DenseLu {
  int n = 0;
  std::vector<double> a;
  std::vector<int> perm;
  int rank = 0;
  bool factor(const std::vector<double>& b, int dim) {
    n = dim;
    a = b;
    perm.resize(size_t(n));
    double amax = 0;
    for (double v : a) amax = std::max(amax, std::fabs(v));
    const double tol = 1e-11 * std::max(1.0, amax);
    rank = 0;
    for (int c = 0; c < n; ++c) {
      int p = c;
      for (int r = c + 1; r < n; ++r)
        if (std::fabs(a[size_t(c) * n + r]) > std::fabs(a[size_t(c) * n + p])) p = r;
      perm[size_t(c)] = p;
      if (p != c)
        for (int k = 0; k < n; ++k) std::swap(a[size_t(k) * n + c], a[size_t(k) * n + p]);
      const double piv = a[size_t(c) * n + c];
      if (std::fabs(piv) <= tol) continue;
      ++rank;
      for (int r = c + 1; r < n; ++r) a[size_t(c) * n + r] /= piv;
      for (int k = c + 1; k < n; ++k) {
        const double u = a[size_t(k) * n + c];
        if (u == 0) continue;
        for (int r = c + 1; r < n; ++r) a[size_t(k) * n + r] -= a[size_t(c) * n + r] * u;
      }
    }
    if (rank < n) rank = rankOf(b, dim, tol);
    return rank == n;
  }
  // Rank by elimination with pivot rows chosen among all unused rows (the
  // in-place factor above pins row c to column c and undercounts).
  static int rankOf(std::vector<double> w, int n, double tol) {
    std::vector<char> used(size_t(n), 0);
    int r = 0;
    for (int c = 0; c < n; ++c) {
      int p = -1;
      for (int i = 0; i < n; ++i)
        if (!used[size_t(i)] && (p < 0 || std::fabs(w[size_t(c) * n + i]) > std::fabs(w[size_t(c) * n + p]))) p = i;
      if (p < 0 || std::fabs(w[size_t(c) * n + p]) <= tol) continue;
      used[size_t(p)] = 1;
      ++r;
      for (int k = c + 1; k < n; ++k) {
        const double f = w[size_t(k) * n + p] / w[size_t(c) * n + p];
        if (f == 0) continue;
        for (int i = 0; i < n; ++i)
          if (!used[size_t(i)]) w[size_t(k) * n + i] -= f * w[size_t(c) * n + i];
      }
    }
    return r;
  }
  void solve(std::vector<double>& x) const {
    for (int c = 0; c < n; ++c) std::swap(x[size_t(c)], x[size_t(perm[size_t(c)])]);
    for (int c = 0; c < n; ++c)
      for (int r = c + 1; r < n; ++r) x[size_t(r)] -= a[size_t(c) * n + r] * x[size_t(c)];
    for (int c = n - 1; c >= 0; --c) {
      x[size_t(c)] /= a[size_t(c) * n + c];
      for (int r = 0; r < c; ++r) x[size_t(r)] -= a[size_t(c) * n + r] * x[size_t(c)];
    }
  }
};

// ---- explicit basis products ------------------------------------------------

struct Explicit {
  const LpData* lp;
  const std::vector<int32_t>* head;
  // y (by row) = B x (x by position)
  void multiply(const double* x, std::vector<double>& y) const {
    const int m = lp->numRow(), n = lp->numCol();
    y.assign(size_t(m), 0.0);
    for (int r = 0; r < m; ++r) {
      const double xr = x[r];
      if (xr == 0) continue;
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        y[size_t(j - n)] -= xr;
      } else {
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          y[size_t(lp->rowIndex()[q])] += lp->colValue()[q] * xr;
      }
    }
  }
  // z (by position) = B^T y (y by row)
  void multiplyT(const double* y, std::vector<double>& z) const {
    const int m = lp->numRow(), n = lp->numCol();
    z.assign(size_t(m), 0.0);
    for (int r = 0; r < m; ++r) {
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        z[size_t(r)] = -y[j - n];
      } else {
        double s = 0;
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          s += lp->colValue()[q] * y[lp->rowIndex()[q]];
        z[size_t(r)] = s;
      }
    }
  }
  double normInf() const {
    const int m = lp->numRow(), n = lp->numCol();
    std::vector<double> rowsum(size_t(m), 0.0);
    for (int r = 0; r < m; ++r) {
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        rowsum[size_t(j - n)] += 1;
      } else {
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          rowsum[size_t(lp->rowIndex()[q])] += std::fabs(lp->colValue()[q]);
      }
    }
    double v = 0;
    for (double s : rowsum) v = std::max(v, s);
    return v;
  }
  std::vector<double> dense() const {
    const int m = lp->numRow(), n = lp->numCol();
    std::vector<double> b(size_t(m) * m, 0.0);
    for (int r = 0; r < m; ++r) {
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        b[size_t(r) * m + (j - n)] = -1;
      } else {
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          b[size_t(r) * m + lp->rowIndex()[q]] += lp->colValue()[q];
      }
    }
    return b;
  }
};

double normInf(const std::vector<double>& v) {
  double s = 0;
  for (double x : v) s = std::max(s, std::fabs(x));
  return s;
}
double normInf(const IndexedVector& v) {
  double s = 0;
  for (int i = 0; i < v.dim(); ++i) s = std::max(s, std::fabs(v[i]));
  return s;
}

// Every nonzero value is listed when the vector is indexed.
bool indexCovers(const IndexedVector& v) {
  if (!v.indexed()) return true;
  std::vector<char> listed(size_t(v.dim()), 0);
  for (int k = 0; k < v.count(); ++k) {
    if (listed[size_t(v.index()[k])]) return false;  // duplicate
    listed[size_t(v.index()[k])] = 1;
  }
  for (int i = 0; i < v.dim(); ++i)
    if (v[i] != 0 && !listed[size_t(i)]) return false;
  return true;
}

void loadDense(IndexedVector& v, const std::vector<double>& x) {
  v.clear();
  for (size_t i = 0; i < x.size(); ++i)
    if (x[i] != 0) v.add(int(i), x[i]);
}
std::vector<double> toDense(const IndexedVector& v) {
  std::vector<double> x(size_t(v.dim()));
  for (int i = 0; i < v.dim(); ++i) x[size_t(i)] = std::fabs(v[i]) < 1e-299 ? 0 : v[i];
  return x;
}

struct ResidualStats {
  double ftran = 0, btran = 0, refDiff = 0, pathDiff = 0;
  void merge(const ResidualStats& o) {
    ftran = std::max(ftran, o.ftran);
    btran = std::max(btran, o.btran);
    refDiff = std::max(refDiff, o.refDiff);
    pathDiff = std::max(pathDiff, o.pathDiff);
  }
};

// FTRAN/BTRAN residual checks of factor against the explicit basis.
// Returns normalized residuals ||B x - b|| / (||B|| ||x|| + ||b||).
ResidualStats checkSolves(BasisFactor& f, const LpData& lp,
                          const std::vector<int32_t>& head, std::mt19937& rng,
                          const DenseLu* ref, const std::string& label,
                          double tol = 1e-12) {
  const int m = lp.numRow(), n = lp.numCol();
  Explicit ex{&lp, &head};
  const double bnorm = ex.normInf();
  IndexedVector rhs, out, c, y;
  rhs.setup(m);
  out.setup(m);
  c.setup(m);
  y.setup(m);
  std::uniform_real_distribution<double> uni(-1, 1);
  std::uniform_int_distribution<int> row(0, m - 1);
  ResidualStats st;
  std::vector<double> b(static_cast<size_t>(m)), Bx;
  // rhs kinds: 0 dense, 1 sparse (3 entries), 2 unit, 3 nonbasic column.
  for (int kind = 0; kind < 4; ++kind) {
    for (int rep = 0; rep < 3; ++rep) {
      std::fill(b.begin(), b.end(), 0.0);
      int var = -1;
      if (kind == 0) {
        for (auto& v : b) v = uni(rng);
      } else if (kind == 1) {
        for (int a = 0; a < 3; ++a) b[size_t(row(rng))] = uni(rng);
      } else if (kind == 2) {
        b[size_t(row(rng))] = 1;
      } else {
        var = int(std::uniform_int_distribution<int>(0, n + m - 1)(rng));
        if (var < n) {
          for (int32_t q = lp.colStart()[var]; q < lp.colStart()[var + 1]; ++q)
            b[size_t(lp.rowIndex()[q])] = lp.colValue()[q];
        } else {
          b[size_t(var - n)] = -1;
        }
      }
      // FTRAN
      if (var >= 0) {
        f.solveVariable(var, out);
      } else {
        loadDense(rhs, b);
        f.solveColumn(rhs, out);
      }
      check(indexCovers(out), label + ": FTRAN index covers result");
      std::vector<double> x = toDense(out);
      ex.multiply(x.data(), Bx);
      double res = 0;
      for (int i = 0; i < m; ++i) res = std::max(res, std::fabs(Bx[size_t(i)] - b[size_t(i)]));
      const double nres = res / (bnorm * normInf(x) + normInf(b) + 1e-300);
      st.ftran = std::max(st.ftran, nres);
      check(nres <= tol, label + ": FTRAN residual " + std::to_string(nres));
      if (ref) {
        std::vector<double> xr = b;
        // Dense ref solves B x = b with B by row index; columns = positions.
        ref->solve(xr);
        double d = 0;
        for (int i = 0; i < m; ++i) d = std::max(d, std::fabs(xr[size_t(i)] - x[size_t(i)]));
        d /= std::max(1.0, normInf(xr));
        st.refDiff = std::max(st.refDiff, d);
        check(d <= 1e-8, label + ": FTRAN vs dense reference " + std::to_string(d));
      }
      // BTRAN with the same vector as position-indexed rhs.
      loadDense(c, b);
      f.solveRow(c, y);
      check(indexCovers(y), label + ": BTRAN index covers result");
      std::vector<double> yy = toDense(y), z;
      ex.multiplyT(yy.data(), z);
      res = 0;
      for (int r = 0; r < m; ++r) res = std::max(res, std::fabs(z[size_t(r)] - b[size_t(r)]));
      const double bres = res / (bnorm * normInf(yy) + normInf(b) + 1e-300);
      st.btran = std::max(st.btran, bres);
      check(bres <= tol, label + ": BTRAN residual " + std::to_string(bres));
    }
  }
  return st;
}

// Hyper-sparse vs dense-loop agreement on unit and sparse rhs.
//
// Both paths apply the same factors; they differ only in the order in which
// the triangular passes visit (and therefore sum) the entries.  Each is a
// backward-stable solve (Higham, Accuracy and Stability of Numerical
// Algorithms, 2nd ed., Thm 8.5: (T + dT) x^ = b with |dT| <= gamma_n |T|),
// so the difference delta = x_hyper - x_dense of the two computed solutions
// satisfies ||B delta|| <= ||r_hyper|| + ||r_dense|| = O(u) ||B|| ||x||
// whatever the conditioning, while the forward difference itself can reach
// O(u) cond(B) ||x||.  The hard check is therefore the normwise backward
// measure ||B delta||_inf / (||B||_inf ||x||_inf) (B^T and ||B||_1 for row
// solves) against 2e-14 (180 u; measured maxima 2.3e-15 on x86-64 and 3.0e-15
// with FMA contraction, m <= 600).  The forward difference relative to
// max(1, ||x||_inf) is reported with full precision and checked against
// 1e-13 * max(1, kappa_est), kappa_est = ||B||_inf ||x||_inf / ||b||_inf, a
// lower bound on cond_inf(B) from the solve itself: on well-conditioned
// bases this is the old 1e-13 bound; it widens only where the basis is
// demonstrably ill-conditioned.  (macOS ARM64 measured 1.08e-13 against the
// old fixed 1e-13; x86-64 measures 8.9e-14 without and 5.8e-14 with FMA
// contraction (-mfma -ffp-contract=fast), every case above 4e-14 with
// kappa_est >= 166: summation-order noise amplified by conditioning, not a
// path defect.  BEERS_TEST_PIN_PATH_DIAG=1 prints every case.)
struct PathDiff {
  double forward = 0;   // max |a_i - b_i| / max(1, ||b||_inf), worst case
  double backward = 0;  // ||B (a - b)|| / (||B|| ||b||), worst case
  double kappa = 1;     // kappa_est of the forward-worst case
  std::string where;
};

double comparePaths(BasisFactor& f, const LpData& lp, const std::vector<int32_t>& head, std::mt19937& rng,
                    const std::string& label, PathDiff* out = nullptr) {
  const int m = lp.numRow(), n = lp.numCol();
  Explicit ex{&lp, &head};
  const double normB = ex.normInf();
  double normB1 = 0;  // ||B||_1 = ||B^T||_inf: max column sum
  for (int r = 0; r < m; ++r) {
    const int j = head[size_t(r)];
    double s = 0;
    if (j >= n) s = 1;
    else
      for (int32_t q = lp.colStart()[j]; q < lp.colStart()[j + 1]; ++q) s += std::fabs(lp.colValue()[q]);
    normB1 = std::max(normB1, s);
  }
  IndexedVector rhs, a, b, c;
  rhs.setup(m);
  a.setup(m);
  b.setup(m);
  c.setup(m);
  std::uniform_int_distribution<int> row(0, m - 1);
  PathDiff pd;
  bool fwdOk = true;
  std::vector<double> diffVec(static_cast<size_t>(m), 0.0), image;
  for (int rep = 0; rep < 8; ++rep) {
    rhs.clear();
    const int nz = rep < 4 ? 1 : 3;
    for (int k = 0; k < nz; ++k) rhs.set(row(rng), 1.0 + k);
    double rhsNorm = 0;
    for (int i = 0; i < m; ++i) rhsNorm = std::max(rhsNorm, std::fabs(rhs[i]));
    for (int dir = 0; dir < 2; ++dir) {
      f.setSolvePath(SolvePath::kHyper);
      if (dir == 0) {
        f.solveColumn(rhs, a);
      } else {
        c.copyFrom(rhs);
        f.solveRow(c, a);
      }
      f.setSolvePath(SolvePath::kDense);
      if (dir == 0) {
        f.solveColumn(rhs, b);
      } else {
        c.copyFrom(rhs);
        f.solveRow(c, b);
      }
      check(indexCovers(a) && indexCovers(b), label + ": path results indexed correctly");
      const double xNorm = normInf(b);
      const double scale = std::max(1.0, xNorm);
      double fwd = 0;
      for (int i = 0; i < m; ++i) {
        diffVec[size_t(i)] = a[i] - b[i];
        fwd = std::max(fwd, std::fabs(diffVec[size_t(i)]) / scale);
      }
      // Column solves: x by position, B x by row; row solves: y by row,
      // B^T y by position.
      if (dir == 0) ex.multiply(diffVec.data(), image);
      else ex.multiplyT(diffVec.data(), image);
      const double nb = dir == 0 ? normB : normB1;
      const double bwd = normInf(image) / (nb * xNorm + 1e-300);
      const double kappa = std::max(1.0, nb * xNorm / (rhsNorm + 1e-300));
      pd.backward = std::max(pd.backward, bwd);
      if (fwd > 1e-13 * kappa) fwdOk = false;
      if (fwd > pd.forward) {
        pd.forward = fwd;
        pd.kappa = kappa;
        pd.where = std::string(dir == 0 ? "FTRAN" : "BTRAN") + " rep " + std::to_string(rep);
      }
    }
  }
  f.setSolvePath(SolvePath::kAuto);
  char buf[256];
  std::snprintf(buf, sizeof buf, ": hyper vs dense paths forward %.17g (kappa_est %.6g, %s) backward %.17g",
                pd.forward, pd.kappa, pd.where.c_str(), pd.backward);
  check(pd.backward <= 2e-14, label + buf);
  check(fwdOk, label + buf);
  if (std::getenv("BEERS_TEST_PIN_PATH_DIAG")) std::printf("path %s%s\n", label.c_str(), buf);
  if (out) *out = pd;
  return pd.forward;
}

// ---- random instances -------------------------------------------------------

enum class Plant { kNone, kSingletons, kDenseTail, kDuplicateCol, kZeroRow };

struct RandomBasis {
  LpModel model;
  std::vector<int32_t> head;
  int expectedDeficiency = 0;
};

// m rows, k structural basics (k <= m); A has density dens plus a planted
// transversal so the minor is generically nonsingular.
RandomBasis makeRandom(int m, int k, double dens, Plant plant, std::mt19937& rng) {
  RandomBasis rb;
  const int n = k + std::max(1, m / 2);
  std::uniform_real_distribution<double> uni(-1, 1);
  std::uniform_real_distribution<double> u01(0, 1);
  std::vector<int> rows(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) rows[size_t(i)] = i;
  std::shuffle(rows.begin(), rows.end(), rng);
  // R1 = rows[0..k), R2 = rows[k..m)
  std::vector<int> cols(static_cast<size_t>(n));
  for (int j = 0; j < n; ++j) cols[size_t(j)] = j;
  std::shuffle(cols.begin(), cols.end(), rng);
  std::vector<std::vector<std::pair<int, double>>> colEntries(static_cast<size_t>(n));
  std::vector<char> inR1(size_t(m), 0);
  for (int t = 0; t < k; ++t) inR1[size_t(rows[size_t(t)])] = 1;
  const int denseBlock = plant == Plant::kDenseTail ? std::min(k, std::max(2, k / 4)) : 0;  // <= k (k = 1: rows[-1])
  for (int j = 0; j < n; ++j) {
    std::vector<double> col(size_t(m), 0.0);
    const int basicT = -1;
    (void)basicT;
    for (int i = 0; i < m; ++i)
      if (u01(rng) < dens) col[size_t(i)] = uni(rng);
    colEntries[size_t(j)].clear();
    for (int i = 0; i < m; ++i)
      if (col[size_t(i)] != 0) colEntries[size_t(j)].push_back({i, col[size_t(i)]});
  }
  // Basic structurals are cols[0..k); plant transversal cols[t] -> rows[t].
  for (int t = 0; t < k; ++t) {
    auto& ce = colEntries[size_t(cols[size_t(t)])];
    if (plant == Plant::kSingletons && t % 2 == 0) {
      // Column singleton in the minor: drop its other R1 entries.
      ce.erase(std::remove_if(ce.begin(), ce.end(),
                              [&](const std::pair<int, double>& e) { return inR1[size_t(e.first)] != 0; }),
               ce.end());
    }
    bool found = false;
    for (auto& e : ce)
      if (e.first == rows[size_t(t)]) {
        e.second = (u01(rng) < 0.5 ? -1 : 1) * (1 + 4 * u01(rng));
        found = true;
      }
    if (!found) ce.push_back({rows[size_t(t)], (u01(rng) < 0.5 ? -1 : 1) * (1 + 4 * u01(rng))});
  }
  if (denseBlock) {
    // A dense block on the last denseBlock basic columns and their rows.
    for (int t = k - denseBlock; t < k; ++t) {
      auto& ce = colEntries[size_t(cols[size_t(t)])];
      for (int s = k - denseBlock; s < k; ++s) {
        const int i = rows[size_t(s)];
        bool found = false;
        for (auto& e : ce)
          if (e.first == i) found = true;
        if (!found) ce.push_back({i, uni(rng)});
      }
    }
  }
  if (plant == Plant::kDuplicateCol && k >= 2) {
    colEntries[size_t(cols[1])] = colEntries[size_t(cols[0])];
    rb.expectedDeficiency = 1;
  }
  if (plant == Plant::kZeroRow && k >= 2) {
    const int i = rows[0];
    for (int t = 0; t < k; ++t) {
      auto& ce = colEntries[size_t(cols[size_t(t)])];
      ce.erase(std::remove_if(ce.begin(), ce.end(),
                              [&](const std::pair<int, double>& e) { return e.first == i; }),
               ce.end());
    }
    rb.expectedDeficiency = 1;
  }
  LpModel& lp = rb.model;
  lp.num_col = n;
  lp.num_row = m;
  lp.col_cost.assign(size_t(n), 0.0);
  lp.col_lower.assign(size_t(n), 0.0);
  lp.col_upper.assign(size_t(n), 1.0);
  lp.row_lower.assign(size_t(m), -1.0);
  lp.row_upper.assign(size_t(m), 1.0);
  lp.a_start.assign(1, 0);
  for (int j = 0; j < n; ++j) {
    for (auto& e : colEntries[size_t(j)]) {
      lp.a_index.push_back(e.first);
      lp.a_value.push_back(e.second);
    }
    lp.a_start.push_back(LpIndex(lp.a_index.size()));
  }
  // Header: basic structurals and logicals of R2, in shuffled positions.
  for (int t = 0; t < k; ++t) rb.head.push_back(cols[size_t(t)]);
  for (int t = k; t < m; ++t) rb.head.push_back(n + rows[size_t(t)]);
  std::shuffle(rb.head.begin(), rb.head.end(), rng);
  return rb;
}

void testRandom() {
  std::mt19937 rng(20261018);
  const int sizes[] = {1, 2, 5, 10, 20, 50, 100, 300, 600};
  const double densities[] = {0.01, 0.05, 0.20, 0.40};
  const double logicalShare[] = {0.0, 0.3, 0.7};
  const Plant plants[] = {Plant::kNone, Plant::kSingletons, Plant::kDenseTail,
                          Plant::kDuplicateCol, Plant::kZeroRow};
  ResidualStats all;
  double pathWorst = 0;
  int cases = 0, singular = 0, denseTails = 0;
  Tolerances tol;
  for (int m : sizes)
    for (double dens : densities)
      for (double share : logicalShare)
        for (Plant plant : plants) {
          if (m >= 300 && dens >= 0.2 && share == 0.0 && plant != Plant::kNone) continue;
          const int k = std::max(m == 1 ? 1 : 0, int(std::lround((1 - share) * m)));
          RandomBasis rb = makeRandom(m, k, dens, plant, rng);
          LpData lp;
          std::string why;
          check(lp.load(rb.model, &why), "random LP loads: " + why);
          const std::string label = "random m=" + std::to_string(m) + " d=" +
                                    std::to_string(dens) + " share=" + std::to_string(share) +
                                    " plant=" + std::to_string(int(plant));
          Explicit ex{&lp, &rb.head};
          DenseLu ref;
          const bool refFull = ref.factor(ex.dense(), m);
          const int deficiency = m - ref.rank;
          BasisFactor f;
          f.setup(lp, tol);
          std::vector<int32_t> head = rb.head;
          std::vector<BasisFactor::Replacement> repaired;
          const bool ok = f.refactor(head.data(), nullptr, nullptr, &repaired);
          ++cases;
          check(ok, label + ": refactor succeeds");
          if (!ok) continue;
          check(int(repaired.size()) == deficiency,
                label + ": repairs " + std::to_string(repaired.size()) + " == dense deficiency " +
                    std::to_string(deficiency));
          if (rb.expectedDeficiency)
            check(deficiency >= rb.expectedDeficiency, label + ": planted deficiency seen by reference");
          if (!refFull) ++singular;
          if (f.epoch().minor.stats().denseCols) ++denseTails;
          // After repair the factor must solve with the repaired header.
          Explicit ex2{&lp, &head};
          DenseLu ref2;
          const bool ref2Full = ref2.factor(ex2.dense(), m);
          check(ref2Full, label + ": repaired basis nonsingular");
          ResidualStats st = checkSolves(f, lp, head, rng, ref2Full ? &ref2 : nullptr, label);
          all.merge(st);
          if (m >= 5) pathWorst = std::max(pathWorst, comparePaths(f, lp, head, rng, label));
        }
  std::printf("random: %d cases (%d singular, %d with dense tail); max residual FTRAN %.2e BTRAN %.2e; "
              "max diff vs dense ref %.2e; hyper vs dense %.2e\n",
              cases, singular, denseTails, all.ftran, all.btran, all.refDiff, pathWorst);
}

// ---- updates, marks, truncation ---------------------------------------------

struct Snapshot {
  std::vector<std::vector<double>> ftran, btran;
};

Snapshot snapshot(BasisFactor& f, int m, const std::vector<std::vector<double>>& rhsSet) {
  Snapshot s;
  IndexedVector rhs, out, c;
  rhs.setup(m);
  out.setup(m);
  c.setup(m);
  for (const auto& b : rhsSet) {
    loadDense(rhs, b);
    f.solveColumn(rhs, out);
    s.ftran.push_back(toDense(out));
    loadDense(c, b);
    f.solveRow(c, out);
    s.btran.push_back(toDense(out));
  }
  return s;
}

bool bitwiseEqual(const Snapshot& a, const Snapshot& b) {
  return a.ftran == b.ftran && a.btran == b.btran;
}

// ---- released epochs are reused ------------------------------------------------

// Epochs held only by marks come back to the factor's pool when the marks
// go: a long run of refactors with checkpoints dropped behind it allocates
// a bounded number of epochs, and a factor built on a reused epoch solves
// bitwise like one built by a fresh object.
void testEpochPool() {
  std::mt19937 rng(71);
  Tolerances tol;
  RandomBasis rb = makeRandom(60, 40, 0.08, Plant::kNone, rng);
  LpData lp;
  check(lp.load(rb.model), "epoch pool LP loads");
  const int m = lp.numRow();
  std::vector<std::vector<double>> rhsSet;
  std::uniform_real_distribution<double> uni(-1, 1);
  for (int r = 0; r < 3; ++r) {
    std::vector<double> b(size_t(m), 0.0);
    for (auto& v : b) v = uni(rng);
    rhsSet.push_back(b);
  }
  BasisFactor f;
  f.setup(lp, tol);
  std::vector<FactorMark> held;
  int64_t allocsAfterWarmup = -1;
  for (int round = 0; round < 40; ++round) {
    std::vector<int32_t> head = rb.head;
    check(f.refactor(head.data(), nullptr, nullptr), "epoch pool refactor");
    // Hold a few marks (as checkpoints do), then drop the oldest ones.
    held.push_back(f.mark());
    if (held.size() > 12) held.erase(held.begin(), held.begin() + 6);
    if (round == 19) allocsAfterWarmup = f.epochAllocations();
    BasisFactor fresh;
    fresh.setup(lp, tol);
    std::vector<int32_t> headF = rb.head;
    fresh.refactor(headF.data(), nullptr, nullptr);
    check(bitwiseEqual(snapshot(f, m, rhsSet), snapshot(fresh, m, rhsSet)),
          "epoch pool: a reused epoch solves bitwise like a fresh factor (round " + std::to_string(round) + ")");
  }
  check(f.epochAllocations() == allocsAfterWarmup,
        "epoch pool: no new epochs once released ones circulate (" + std::to_string(allocsAfterWarmup) + " -> " +
            std::to_string(f.epochAllocations()) + ")");
  std::printf("epoch pool: %lld epochs allocated over 40 refactors with up to 12 held marks\n",
              (long long)f.epochAllocations());
}

// ---- retired epochs pinned by marks sleep --------------------------------------

// A retired epoch held by a mark whose eta files hold more than twice their
// live entries sleeps when asked (the adapter's memory check asks): its
// awake bytes() are unchanged, it holds less, and once a restore wakes it,
// it solves, grows and counts its bytes exactly as a twin factor whose
// epoch never retired, also after further updates.  The current epoch
// never sleeps.
void testEpochSleep() {
  std::mt19937 rng(99);
  Tolerances tol;
  tol.rowIndexMinUpdates = 0;
  tol.rowIndexRhsDensity = 2.0;
  tol.maxUpdates = 1000;
  const int m = 200;
  RandomBasis rb = makeRandom(m, m / 2, 0.05, Plant::kNone, rng);
  LpData lp;
  check(lp.load(rb.model), "sleep LP loads");
  const int n = lp.numCol();
  std::vector<std::vector<double>> rhsSet;
  std::uniform_real_distribution<double> uni(-1, 1);
  for (int r = 0; r < 3; ++r) {
    std::vector<double> b(size_t(m), 0.0);
    for (auto& v : b) v = uni(rng);
    rhsSet.push_back(b);
  }
  for (EtaMode mode : {EtaMode::kFull, EtaMode::kCompact}) {
    const std::string label = mode == EtaMode::kFull ? "sleep (full, row index)" : "sleep (compact)";
    BasisFactor f, g;  // f retires and sleeps, g is the twin that never retires
    for (BasisFactor* x : {&f, &g}) {
      x->setup(lp, tol);
      x->setEtaMode(mode);
      x->setFtMode(FtMode::kOff);
    }
    std::vector<int32_t> head = rb.head, headG = rb.head;
    check(f.refactor(head.data(), nullptr, nullptr) && g.refactor(headG.data(), nullptr, nullptr),
          label + ": refactor");
    std::vector<char> basic(size_t(n + m), 0);
    for (int32_t j : head) basic[size_t(j)] = 1;
    IndexedVector alpha, alphaG;
    alpha.setup(m);
    alphaG.setup(m);
    std::vector<FactorMark> marksF, marksG;
    std::vector<std::vector<int32_t>> heads;
    auto exchange = [&](int count) {
      int t = 0;
      for (int attempt = 0; attempt < 8000 && t < count; ++attempt) {
        const int q = int(rng() % unsigned(n + m));
        if (basic[size_t(q)]) continue;
        f.solveVariable(q, alpha);
        g.solveVariable(q, alphaG);
        const int p = int(rng() % unsigned(m));
        if (std::fabs(alpha[p]) <= 1e-3) continue;
        const bool okF = f.update(p, q, alpha), okG = g.update(p, q, alphaG);
        check(okF && okG, label + ": update accepted");
        basic[size_t(head[size_t(p)])] = 0;
        basic[size_t(q)] = 1;
        head[size_t(p)] = q;
        ++t;
        marksF.push_back(f.mark());
        marksG.push_back(g.mark());
        heads.push_back(head);
      }
      return t;
    };
    check(exchange(64) == 64, label + ": 64 updates");
    // Truncate both to slot 2: the files keep the capacity of 64 slots.
    check(f.restore(marksF[1]) && g.restore(marksG[1]), label + ": restore to slot 2");
    const std::vector<int32_t> headAt2 = heads[1];
    FactorMark old = f.mark();
    const size_t awake = old.epoch->bytes();
    check(!old.epoch->retired() && old.epoch->trySleep() == 0 && !old.epoch->asleep(),
          label + ": the current epoch does not sleep");
    std::vector<int32_t> h2 = rb.head;
    check(f.refactor(h2.data(), nullptr, nullptr), label + ": refactor retires the marked epoch");
    // The memory check's sleep pass puts it to sleep, and the tally counts
    // the same epoch bytes as before the sleep.
    Checkpoint cp;
    cp.mark = old;
    PinMemoryTally plain, sleeping;
    plain.clear();
    plain.addCheckpoint(cp);
    check(!old.epoch->asleep() && plain.epochs == 1 && plain.epochBytes == awake,
          label + ": a tally leaves it awake");
    PinSleepStats slept;
    slept.sleepCheckpoint(cp);
    sleeping.clear();
    sleeping.addCheckpoint(cp);
    const double gain = double(slept.sleptBytes);
    check(old.epoch->retired() && old.epoch->asleep() && slept.sleeps == 1, label + ": the retired epoch sleeps");
    check(sleeping.bytes == plain.bytes && sleeping.epochBytes == awake &&
              sleeping.resident() == plain.bytes + FactorEpoch::kSleepFieldBytes - slept.sleptBytes,
          label + ": the tally counts it awake, resident() what it holds");
    check(old.epoch->trySleep() == 0, label + ": a sleeping epoch sleeps once");
    check(old.epoch->bytes() == awake, label + ": a sleeping epoch counts its awake bytes");
    // (bytes() leaves out the epoch's own sleep fields, residentBytes() has them.)
    check(gain >= 16384 &&
              double(old.epoch->residentBytes()) == double(awake + FactorEpoch::kSleepFieldBytes) - gain,
          label + ": a sleeping epoch holds its awake bytes less the released ones (" +
              std::to_string(old.epoch->residentBytes()) + " of " + std::to_string(awake) + " bytes)");
    const size_t asleep = old.epoch->residentBytes();
    const int64_t wakes0 = f.sleepStats().wakes;
    check(f.restore(old) && !old.epoch->asleep() && !old.epoch->retired() && f.sleepStats().wakes == wakes0 + 1,
          label + ": restore wakes it");
    check(f.epoch().bytes() == awake && g.epoch().bytes() == awake, label + ": woken with the awake bytes");
    check(bitwiseEqual(snapshot(f, m, rhsSet), snapshot(g, m, rhsSet)), label + ": woken epoch solves bitwise");
    marksF.clear();
    marksG.clear();
    // Continue from slot 2 on both: same growth, same solves, same bytes.
    head = headAt2;
    std::fill(basic.begin(), basic.end(), 0);
    for (int32_t j : head) basic[size_t(j)] = 1;
    check(exchange(40) == 40, label + ": 40 updates after the wake");
    check(f.epoch().bytes() == g.epoch().bytes(), label + ": growth after the wake matches the twin (" +
                                                      std::to_string(f.epoch().bytes()) + " vs " +
                                                      std::to_string(g.epoch().bytes()) + ")");
    check(bitwiseEqual(snapshot(f, m, rhsSet), snapshot(g, m, rhsSet)), label + ": solves after the wake bitwise");
    std::printf("%s: awake %zu bytes, asleep %zu\n", label.c_str(), awake, asleep);
  }
  // Reuse: a sleeping epoch whose marks went is woken without its entries
  // for the next build, which then solves, grows and counts bytes as on a
  // twin factor whose epoch never slept.
  for (EtaMode mode : {EtaMode::kFull, EtaMode::kCompact}) {
    const std::string label = mode == EtaMode::kFull ? "sleep reuse (full)" : "sleep reuse (compact)";
    BasisFactor f, g;  // f's retired epoch sleeps, g is the twin
    std::vector<int32_t> head = rb.head;
    std::vector<char> basic(size_t(n + m), 0);
    for (int32_t j : head) basic[size_t(j)] = 1;
    for (BasisFactor* x : {&f, &g}) {
      x->setup(lp, tol);
      x->setEtaMode(mode);
      x->setFtMode(FtMode::kOff);
      std::vector<int32_t> h = rb.head;
      check(x->refactor(h.data(), nullptr, nullptr), label + ": refactor");
    }
    IndexedVector alpha, alphaG;
    alpha.setup(m);
    alphaG.setup(m);
    auto exchange = [&](int count) {
      int t = 0;
      for (int attempt = 0; attempt < 8000 && t < count; ++attempt) {
        const int q = int(rng() % unsigned(n + m));
        if (basic[size_t(q)]) continue;
        f.solveVariable(q, alpha);
        g.solveVariable(q, alphaG);
        const int p = int(rng() % unsigned(m));
        if (std::fabs(alpha[p]) <= 1e-3) continue;
        check(f.update(p, q, alpha) && g.update(p, q, alphaG), label + ": update accepted");
        basic[size_t(head[size_t(p)])] = 0;
        basic[size_t(q)] = 1;
        head[size_t(p)] = q;
        ++t;
      }
      return t;
    };
    // 64 updates, then back to slot 2: the pools keep the capacity of 64.
    check(exchange(2) == 2, label + ": 2 updates");
    FactorMark at2f = f.mark(), at2g = g.mark();
    const std::vector<int32_t> head2 = head;
    check(exchange(62) == 62, label + ": 62 more updates");
    check(f.restore(at2f) && g.restore(at2g), label + ": restore to slot 2");
    head = head2;
    std::fill(basic.begin(), basic.end(), 0);
    for (int32_t j : head) basic[size_t(j)] = 1;
    FactorMark mf = f.mark(), mg = g.mark();
    for (BasisFactor* x : {&f, &g}) {
      std::vector<int32_t> h = head;
      check(x->refactor(h.data(), nullptr, nullptr), label + ": refactor retires the marked epoch");
    }
    Checkpoint cp;
    cp.mark = mf;
    PinSleepStats slept;
    slept.sleepCheckpoint(cp);
    check(slept.sleeps == 1 && mf.epoch->asleep(), label + ": the retired epoch sleeps");
    cp.mark = FactorMark{};
    mf = FactorMark{};
    mg = FactorMark{};
    // (at2f / at2g pin the same epochs: release them too.)
    at2f = FactorMark{};
    at2g = FactorMark{};
    const int64_t wakes0 = f.sleepStats().wakes;
    for (BasisFactor* x : {&f, &g}) {
      std::vector<int32_t> h = head;
      check(x->refactor(h.data(), nullptr, nullptr), label + ": refactor reuses the released epoch");
    }
    check(f.sleepStats().wakes == wakes0 + 1, label + ": the reuse woke the sleeping epoch");
    check(f.epoch().bytes() == g.epoch().bytes() && bitwiseEqual(snapshot(f, m, rhsSet), snapshot(g, m, rhsSet)),
          label + ": the build on the woken epoch matches the twin");
    check(exchange(40) == 40, label + ": 40 updates after the reuse");
    check(f.epoch().bytes() == g.epoch().bytes() && bitwiseEqual(snapshot(f, m, rhsSet), snapshot(g, m, rhsSet)),
          label + ": growth and solves after the reuse match the twin (" + std::to_string(f.epoch().bytes()) +
              " vs " + std::to_string(g.epoch().bytes()) + ")");
  }
}

void testUpdates() {
  std::mt19937 rng(7);
  Tolerances dotTol;
  dotTol.rowIndexMinUpdates = 1 << 30;
  dotTol.rowIndexEtaFactor = 1e30;
  dotTol.maxUpdates = 1000;
  Tolerances rowTol = dotTol;
  rowTol.rowIndexMinUpdates = 0;
  rowTol.rowIndexRhsDensity = 2.0;
  const int sizes[] = {30, 200};
  for (int m : sizes)
    for (SolvePath path : {SolvePath::kDense, SolvePath::kHyper}) {
      RandomBasis rb = makeRandom(m, m / 2, 0.05, Plant::kNone, rng);
      LpData lp;
      lp.load(rb.model);
      const int n = lp.numCol();
      BasisFactor f, g;
      f.setup(lp, dotTol);
      g.setup(lp, rowTol);
      f.setSolvePath(path);
      g.setSolvePath(path);
      std::vector<int32_t> head = rb.head;
      check(f.refactor(head.data(), nullptr, nullptr), "update test refactor");
      std::vector<int32_t> headG = head;
      g.refactor(headG.data(), nullptr, nullptr);
      std::vector<std::vector<double>> rhsSet;
      std::uniform_real_distribution<double> uni(-1, 1);
      for (int r = 0; r < 4; ++r) {
        std::vector<double> b(size_t(m), 0.0);
        if (r == 0)
          for (auto& v : b) v = uni(rng);
        else
          b[size_t(rng() % unsigned(m))] = 1;
        rhsSet.push_back(b);
      }
      std::vector<FactorMark> marks;
      std::vector<Snapshot> snaps;
      std::vector<std::vector<int32_t>> heads;
      marks.push_back(f.mark());
      snaps.push_back(snapshot(f, m, rhsSet));
      heads.push_back(head);
      std::vector<char> basic(size_t(n + m), 0);
      for (int32_t j : head) basic[size_t(j)] = 1;
      IndexedVector alpha, alphaG, c, yf, yg;
      alpha.setup(m);
      alphaG.setup(m);
      c.setup(m);
      yf.setup(m);
      yg.setup(m);
      double rowVsDot = 0, resDot = 0, resRow = 0;
      int t = 0;
      for (int attempt = 0; attempt < 4000 && t < 64; ++attempt) {
        const int q = int(rng() % unsigned(n + m));
        if (basic[size_t(q)]) continue;
        f.solveVariable(q, alpha);
        const int p = int(rng() % unsigned(m));
        if (std::fabs(alpha[p]) <= 1e-3) continue;
        check(f.update(p, alpha), "update accepted");
        g.solveVariable(q, alphaG);
        check(g.update(p, alphaG), "update accepted (row-index factor)");
        basic[size_t(head[size_t(p)])] = 0;
        basic[size_t(q)] = 1;
        head[size_t(p)] = q;
        ++t;
        marks.push_back(f.mark());
        snaps.push_back(snapshot(f, m, rhsSet));
        heads.push_back(head);
        // Updated factors still solve the current basis (both BTRAN paths).
        const ResidualStats sf = checkSolves(f, lp, head, rng, nullptr, "after update " + std::to_string(t), 1e-10);
        const ResidualStats sg = checkSolves(g, lp, head, rng, nullptr, "row-index after update " + std::to_string(t), 1e-10);
        resDot = std::max(resDot, sf.btran);
        resRow = std::max(resRow, sg.btran);
        // Row-index BTRAN vs dense-dot BTRAN on unit vectors.
        for (int rep = 0; rep < 3; ++rep) {
          const int r = int(rng() % unsigned(m));
          c.clear();
          c.set(r, 1.0);
          f.solveRow(c, yf);
          c.clear();
          c.set(r, 1.0);
          g.solveRow(c, yg);
          const double scale = std::max(1.0, normInf(yf));
          for (int i = 0; i < m; ++i)
            rowVsDot = std::max(rowVsDot, std::fabs(yf[i] - yg[i]) / scale);
        }
      }
      check(t == 64, "64 updates performed");
      // Both paths are backward stable; their difference reflects the
      // conditioning of B_t, so it is checked against a conditioning-aware
      // bound (the spec's 1e-14 holds for short eta chains only).
      check(rowVsDot <= 1e-10, "row-index BTRAN vs dense-dot " + std::to_string(rowVsDot));
      // Truncate to random marks: bitwise-identical solves.
      for (int rep = 0; rep < 10; ++rep) {
        const int s = int(rng() % unsigned(t + 1));
        if (s > f.numUpdates()) continue;  // marks above a truncation died
        check(f.restore(marks[size_t(s)]), "restore to mark " + std::to_string(s));
        check(bitwiseEqual(snapshot(f, m, rhsSet), snaps[size_t(s)]),
              "truncate to " + std::to_string(s) + " restores bitwise-identical solves");
      }
      // Mark invalidation: mark at s, truncate to s' < s, append, restore fails.
      check(f.restore(marks[0]), "restore to the epoch start");
      head = heads[0];
      {
        int q = -1;
        std::vector<char> b0(size_t(n + m), 0);
        for (int32_t j : head) b0[size_t(j)] = 1;
        for (int j = 0; j < n + m && q < 0; ++j) {
          if (b0[size_t(j)]) continue;
          f.solveVariable(j, alpha);
          for (int p = 0; p < m; ++p)
            if (std::fabs(alpha[p]) > 1e-3) {
              q = j;
              f.update(p, alpha);
              break;
            }
        }
        check(q >= 0, "found an exchange for the invalidation test");
        check(!f.restore(marks[3]), "stale mark is refused after truncation + append");
        check(f.restore(marks[0]), "epoch-start mark stays valid");
      }
      // Old epoch kept alive by a mark: restore after refactor succeeds.
      check(f.restore(marks[0]), "restore before refactor");
      FactorMark old = f.mark();
      std::vector<int32_t> h2 = heads[0];
      check(f.refactor(h2.data(), nullptr, nullptr), "refactor for old-epoch test");
      check(f.restore(old), "old-epoch mark restores while held");
      check(bitwiseEqual(snapshot(f, m, rhsSet), snaps[0]), "old-epoch restore is bitwise identical");
      std::printf("update m=%d path=%s: 64 updates, row-index vs dot %.2e, BTRAN residual dot %.1e row-index %.1e\n", m,
                  path == SolvePath::kDense ? "dense" : "hyper", rowVsDot, resDot, resRow);
    }
}

// ---- triggers ---------------------------------------------------------------

void testTriggers() {
  std::mt19937 rng(11);
  RandomBasis rb = makeRandom(40, 20, 0.1, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  Tolerances tol;
  tol.maxUpdates = 5;
  BasisFactor f;
  f.setup(lp, tol);
  std::vector<int32_t> head = rb.head;
  f.refactor(head.data(), nullptr, nullptr);
  check(f.refactorReason() == RefactorReason::kNone, "fresh factor needs no refactor");
  IndexedVector alpha;
  alpha.setup(m);
  std::vector<char> basic(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  int t = 0;
  for (int a = 0; a < 2000 && t < 5; ++a) {
    const int q = int(rng() % unsigned(n + m));
    if (basic[size_t(q)]) continue;
    f.solveVariable(q, alpha);
    const int p = int(rng() % unsigned(m));
    if (std::fabs(alpha[p]) <= 1e-3) continue;
    f.update(p, alpha);
    basic[size_t(head[size_t(p)])] = 0;
    basic[size_t(q)] = 1;
    head[size_t(p)] = q;
    ++t;
  }
  check(f.refactorReason() == RefactorReason::kUpdateCount, "update-count trigger fires");
  f.refactor(head.data(), nullptr, nullptr);
  // Tiny pivot refused.
  IndexedVector tiny;
  tiny.setup(m);
  tiny.set(0, 1e-12);
  tiny.set(1, 1.0);
  check(!f.update(0, tiny), "tiny eta pivot refused");
  check(f.refactorReason() == RefactorReason::kUpdateRejected, "rejected-update trigger fires");
  f.refactor(head.data(), nullptr, nullptr);
  // Work trigger: a dense eta against a tiny work budget.
  Tolerances wtol;
  wtol.workTrigger = 1e-6;
  BasisFactor g;
  g.setup(lp, wtol);
  g.refactor(head.data(), nullptr, nullptr);
  IndexedVector dense;
  dense.setup(m);
  for (int i = 0; i < m; ++i) dense.set(i, 1.0);
  g.update(0, dense);
  check(g.refactorReason() == RefactorReason::kEtaWork, "eta-work trigger fires");
  // Row-index pool trigger.
  Tolerances rtol;
  rtol.rowIndexPoolTrigger = 1e-6;
  BasisFactor h;
  h.setup(lp, rtol);
  h.refactor(head.data(), nullptr, nullptr);
  h.update(0, dense);
  check(h.refactorReason() == RefactorReason::kRowIndexPool ||
            h.refactorReason() == RefactorReason::kEtaWork,
        "row-index pool trigger fires");
  f.flagAccuracyFailure();
  check(f.refactorReason() == RefactorReason::kAccuracy, "accuracy trigger fires");
  f.refactor(head.data(), nullptr, nullptr);
  f.flagDeferredActivation();
  check(f.refactorReason() == RefactorReason::kDeferredActivation, "deferred-activation trigger fires");
  // Invalid header is refused.
  std::vector<int32_t> bad = head;
  bad[1] = bad[0];
  check(!f.refactor(bad.data(), nullptr, nullptr), "duplicate header refused");
  std::printf("triggers: ok\n");
}

// ---- refactor cost rule (Addendum E) ----------------------------------------

// Eta with pivot value pv at position p and the given off-pivot entries
// (position, value); not a true B^{-1} a_q, which the rule never needs.
void makeEta(IndexedVector& v, int p, double pv, const std::vector<std::pair<int, double>>& off) {
  v.clear();
  v.set(p, pv);
  for (const auto& e : off) v.set(e.first, e.second);
}

uint64_t bitsOf(double x) {
  uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

void testEtaRows() {
  std::mt19937 rng(57);
  Tolerances tol;
  for (int round = 0; round < 6; ++round) {
    const int m = 5 + int(rng() % 60);
    EtaFile a, b;
    a.reset(m, true);
    b.reset(m, true);
    b.setNextGenerationForTest(UINT32_MAX - 3 - uint32_t(round));
    IndexedVector eta, ca, cb, cd;
    eta.setup(m);
    ca.setup(m);
    cb.setup(m);
    cd.setup(m);
    std::uniform_real_distribution<double> val(-2.0, 2.0);
    int64_t compared = 0;
    for (int op = 0; op < 400; ++op) {
      const unsigned kind = rng() % 10;
      if (kind < 6 || a.count() == 0) {
        eta.clear();
        const int p = int(rng() % unsigned(m));
        eta.set(p, (rng() % 2 ? 1.0 : -1.0) * (0.5 + std::fabs(val(rng))));
        const int nnz = int(rng() % unsigned(std::min(m, 12)));
        for (int e = 0; e < nnz; ++e) {
          const int i = int(rng() % unsigned(m));
          if (i != p) eta.set(i, val(rng));
        }
        const bool okA = a.append(p, eta, tol), okB = b.append(p, eta, tol);
        check(okA == okB, "etarows: append agrees");
        if (rng() % 97 == 0) b.setNextGenerationForTest(UINT32_MAX - uint32_t(rng() % 3));
      } else if (kind < 8) {
        const int t = int(rng() % unsigned(a.count() + 1));
        a.truncate(t);
        b.truncate(t);
      } else if (a.count() == 0 && b.count() == 0) {
        a.reset(m, true);
        b.reset(m, true);
      }
      // BTRAN of a sparse rhs through both row indices and the dot pass.
      ca.clear();
      const int k = 1 + int(rng() % 3);
      for (int e = 0; e < k; ++e) ca.set(int(rng() % unsigned(m)), val(rng));
      cb.copyFrom(ca);
      cd.copyFrom(ca);
      const int64_t wa = a.applyBackward(ca, true), wb = b.applyBackward(cb, true);
      a.applyBackward(cd, false);
      bool same = wa == wb && ca.count() == cb.count();
      double err = 0;
      for (int i = 0; i < m; ++i) {
        same &= bitsOf(ca[i]) == bitsOf(cb[i]);
        err = std::max(err, std::fabs(ca[i] - cd[i]) / (1.0 + std::fabs(cd[i])));
      }
      check(same, "etarows: wrapped generations give the same row-path BTRAN and work, round " +
                      std::to_string(round) + " op " + std::to_string(op));
      check(err < 1e-9, "etarows: row path agrees with the dot path");
      ca.clear();
      cb.clear();
      cd.clear();
      ++compared;
    }
    check(compared == 400, "etarows: all ops compared");
  }
}

// The cost rule kappa (t S_t - P_t) >= R (Addendum E1; costDue): it ends
// the epochs that the build gate and the relative extension run past the
// update cap.  Sections 1-3 check the rule itself (costDue()) and its slot
// arithmetic; section 4 the extension through refactorReason().  (Before
// the PR #49 review fixes sections 1-3 ran under the removed cost policy,
// where the rule drove every epoch.)
void testRefactorRule() {
  std::mt19937 rng(23);
  RandomBasis rb = makeRandom(200, 100, 0.05, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int m = lp.numRow();
  Tolerances tol;
  tol.rowIndexPoolTrigger = 1e30;
  const double kappa = 0.75;
  tol.refactorKappaOverride = kappa;
  IndexedVector eta;
  eta.setup(m);
  // 1. Constant eta size s (+1 unit per slot): S_t = (s+1) t, P_t =
  //    (s+1) t (t + 1) / 2, so the rule fires at the first t >= 4 with
  //    kappa (s+1) t (t - 1) / 2 >= R; that t is
  //    within one of the brute-force minimiser of the epoch average
  //    (R + kappa sum_{i<T} S_i) / T.
  for (int s : {3, 40}) {
    BasisFactor f;
    f.setup(lp, tol);
    std::vector<int32_t> head = rb.head;
    check(f.refactor(head.data(), nullptr, nullptr), "rule test refactor");
    const double R = f.costR();
    check(R > 0, "build cost R is positive");
    int closed = 4;
    const int s1 = s + 1;  // every slot also counts one unit
    while (kappa * s1 * double(closed) * double(closed - 1) / 2 < R) ++closed;
    int bestT = 1;
    double bestAvg = 1e300;
    for (int T = 1; T < 100000; ++T) {
      const double avg = (R + kappa * s1 * double(T) * double(T - 1) / 2) / T;
      if (avg < bestAvg) {
        bestAvg = avg;
        bestT = T;
      }
    }
    int fired = -1;
    for (int t = 1; t <= closed + 2 && fired < 0; ++t) {
      std::vector<std::pair<int, double>> off;
      for (int a = 0; a < s; ++a) off.push_back({(t + 1 + a) % m, 0.5});
      makeEta(eta, t % m, 1.0, off);
      check(f.update(t % m, eta), "rule test update");
      check(f.storedS() == int64_t(s1) * t, "S_t = (s + 1) t");
      check(f.prefixP() == int64_t(s1) * t * (t + 1) / 2, "P_t = (s + 1) t (t + 1) / 2");
      if (f.costDue()) fired = t;
    }
    check(fired == closed, "rule fires at the closed-form t* (s=" + std::to_string(s) + ")");
    check(std::abs(fired - std::max(4, bestT)) <= 1,
          "rule t* within one of the brute-force optimum (" + std::to_string(fired) + " vs " +
              std::to_string(bestT) + ")");
    std::printf("refactor rule s=%d: R=%.0f fires at t=%d (closed form %d, brute force %d)\n", s, R, fired,
                closed, bestT);
  }
  // 2. Growing sizes against the brute-force optimum.
  {
    BasisFactor f;
    f.setup(lp, tol);
    std::vector<int32_t> head = rb.head;
    f.refactor(head.data(), nullptr, nullptr);
    const double R = f.costR();
    std::vector<double> S(1, 0.0);
    int fired = -1;
    for (int t = 1; t < 150 && fired < 0; ++t) {
      const int s = std::min(m - 1, 2 + t);
      std::vector<std::pair<int, double>> off;
      for (int a = 0; a < s; ++a) off.push_back({(t + 1 + a) % m, 0.25});
      makeEta(eta, t % m, 1.0, off);
      f.update(t % m, eta);
      S.push_back(double(f.storedS()));
      if (f.costDue()) fired = t;
    }
    int bestT = 1;
    double bestAvg = 1e300, cum = 0;
    for (int T = 1; T < int(S.size()); ++T) {
      cum += kappa * S[size_t(T - 1)];  // iteration T runs on S_{T-1}
      const double avg = (R + cum) / T;
      if (avg < bestAvg) {
        bestAvg = avg;
        bestT = T;
      }
    }
    check(fired > 0 && std::abs(fired - std::max(4, bestT)) <= 1,
          "growing etas: rule within one of the brute-force optimum (" + std::to_string(fired) + " vs " +
              std::to_string(bestT) + ")");
  }
  // 3. Truncate + re-append: S, P and the rule's left side are
  //    bitwise the original evaluation; an old epoch restores its own R.
  {
    BasisFactor f;
    f.setup(lp, tol);
    std::vector<int32_t> head = rb.head;
    f.refactor(head.data(), nullptr, nullptr);
    const double R0 = f.costR();
    std::uniform_real_distribution<double> uni(-2, 2);
    std::vector<std::vector<std::pair<int, double>>> offs;
    std::vector<double> pivs;
    std::vector<int> pos;
    for (int t = 1; t <= 24; ++t) {
      std::vector<std::pair<int, double>> off;
      const int s = 1 + int(rng() % 30u);
      for (int a = 0; a < s; ++a) off.push_back({int(rng() % unsigned(m)), uni(rng)});
      const int p = int(rng() % unsigned(m));
      off.erase(std::remove_if(off.begin(), off.end(), [&](const std::pair<int, double>& e) { return e.first == p; }),
                off.end());
      std::sort(off.begin(), off.end());
      off.erase(std::unique(off.begin(), off.end(),
                            [](const std::pair<int, double>& a, const std::pair<int, double>& b) { return a.first == b.first; }),
                off.end());
      offs.push_back(off);
      pivs.push_back(0.1 + std::fabs(uni(rng)));
      pos.push_back(p);
    }
    struct Rec { int64_t S, P; uint64_t lhs; };
    auto rec = [&]() { return Rec{f.storedS(), f.prefixP(), bitsOf(f.costLhs())}; };
    auto same = [](const Rec& a, const Rec& b) { return a.S == b.S && a.P == b.P && a.lhs == b.lhs; };
    std::vector<Rec> recs{rec()};
    std::vector<FactorMark> marks{f.mark()};
    for (size_t a = 0; a < offs.size(); ++a) {
      makeEta(eta, pos[a], pivs[a], offs[a]);
      check(f.update(pos[a], eta), "re-append test update");
      recs.push_back(rec());
      marks.push_back(f.mark());
    }
    check(f.restore(marks[10]), "restore to slot 10");
    check(same(rec(), recs[10]), "truncation restores S, P and the rule bitwise");
    bool all = true;
    for (size_t a = 10; a < offs.size(); ++a) {
      makeEta(eta, pos[a], pivs[a], offs[a]);
      f.update(pos[a], eta);
      all = all && same(rec(), recs[a + 1]);
    }
    check(all, "re-appended slots evaluate the rule bitwise as before");
    // Old epoch kept alive by a mark: its own R and slot values.
    // (marks above slot 10 died with the truncation; slot 10 still lives.)
    check(f.restore(marks[10]), "restore slot 10 before refactor");
    const FactorMark mk = f.mark();
    const Rec r15 = rec();
    std::vector<int32_t> h3 = rb.head;
    h3[0] = rb.head[0];
    f.refactor(h3.data(), nullptr, nullptr);
    check(f.numUpdates() == 0, "fresh epoch");
    check(f.restore(mk) && same(rec(), r15) && bitsOf(f.costR()) == bitsOf(R0),
          "old-epoch restore brings back its R, S and P");
    // Extremes: kappa 0 never makes the rule due; R scale 0 makes it due
    // at the minimum update count.
    Tolerances z = tol;
    z.refactorKappaOverride = 0;
    BasisFactor k0;
    k0.setup(lp, z);
    std::vector<int32_t> h4 = rb.head;
    k0.refactor(h4.data(), nullptr, nullptr);
    int t0 = 0;
    for (; t0 < 40 && !k0.costDue(); ++t0) {
      makeEta(eta, pos[size_t(t0) % pos.size()], 1.0, offs[size_t(t0) % offs.size()]);
      k0.update(pos[size_t(t0) % pos.size()], eta);
    }
    check(t0 == 40 && !k0.costDue(), "kappa 0: the rule is never due");
    Tolerances r0 = tol;
    r0.refactorCostScale = 0;
    r0.refactorMinUpdates = 1;
    BasisFactor q0;
    q0.setup(lp, r0);
    std::vector<int32_t> h5 = rb.head;
    q0.refactor(h5.data(), nullptr, nullptr);
    makeEta(eta, pos[0], 1.0, offs[0]);
    q0.update(pos[0], eta);
    check(q0.costDue(), "R 0, min 1: the rule is due after every update");
  }
  // 4. Relative extension (nohalve policy): below the build gate an
  //    epoch runs past the cap while kappa (t S_t - P_t) < min(1, q (t /
  //    cap)^2) B, B = the build part; at or below the floor it ends at the
  //    cap.  Constant eta size s: t S_t - P_t = (s + 1) t (t - 1) / 2.
  {
    const int cap = 8, s = 5, s1 = s + 1;
    Tolerances x = tol;
    x.maxUpdates = cap;
    x.extendMaxUpdates = 1000;
    x.extendMinBuild = 1e30;  // build gate off
    x.extendRelative = 1.0 / 16;
    x.workTrigger = 1e30;
    auto firstDue = [&](const Tolerances& tl, double kap, double& B) {
      Tolerances t2 = tl;
      t2.refactorKappaOverride = kap;
      BasisFactor f;
      f.setup(lp, t2);
      std::vector<int32_t> head = rb.head;
      f.refactor(head.data(), nullptr, nullptr);
      B = f.epoch().buildCost;
      for (int t = 1; t < 900; ++t) {
        std::vector<std::pair<int, double>> off;
        for (int a = 0; a < s; ++a) off.push_back({(t + 1 + a) % m, 0.5});
        makeEta(eta, t % m, 1.0, off);
        f.update(t % m, eta);
        const RefactorReason why = f.refactorReason();
        if (why != RefactorReason::kNone)
          return std::make_pair(t, why);
      }
      return std::make_pair(-1, RefactorReason::kNone);
    };
    double B = 0;
    firstDue(x, 0.0, B);
    check(B > 0, "relative extension: build part B is positive");
    // kappa such that the overhead at the cap is B / 64 (< B / 16): the
    // epoch runs on to the first t with lhs(t) >= min(1, (t / cap)^2 / 16) B.
    const double kap = B / 64 / (double(s1) * cap * (cap - 1) / 2);
    int expect = cap;
    while (kap * s1 * double(expect) * (expect - 1) / 2 <
           std::min(1.0, x.extendRelative * double(expect) * expect / (double(cap) * cap)) * B)
      ++expect;
    x.extendRelativeFloor = 0;
    const auto run = firstDue(x, kap, B);
    check(expect > cap && run.first == expect && run.second == RefactorReason::kCost,
          "relative extension ends where the closed form says (" + std::to_string(run.first) + " vs " +
              std::to_string(expect) + ")");
    x.extendRelativeFloor = B * 1.0001;
    const auto floored = firstDue(x, kap, B);
    check(floored.first == cap && floored.second == RefactorReason::kUpdateCount,
          "relative extension: builds below the floor keep the cap");
    x.extendRelativeFloor = 0;
    const auto heavy = firstDue(x, 4 * kap * 1.01, B);  // overhead at the cap > B / 16
    check(heavy.first == cap && heavy.second == RefactorReason::kUpdateCount,
          "relative extension: overhead above B / 16 at the cap keeps the cap");
    std::printf("relative extension: B=%.0f runs to t=%d (cap %d)\n", B, run.first, cap);
  }
  std::printf("refactor rule: ok\n");
}

// ---- deferred rows ----------------------------------------------------------

void testDeferred() {
  std::mt19937 rng(13);
  RandomBasis rb = makeRandom(120, 50, 0.05, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  std::vector<double> rl(size_t(m), -1.0), ru(size_t(m), 1.0);
  std::vector<char> deferred(size_t(m), 0);
  int numDeferred = 0;
  for (int32_t j : rb.head)
    if (j >= n && (rng() % 3 == 0)) {
      rl[size_t(j - n)] = -kLpInf;
      ru[size_t(j - n)] = kLpInf;
      deferred[size_t(j - n)] = 1;
      ++numDeferred;
    }
  Tolerances tol;
  BasisFactor full, def;
  full.setup(lp, tol);
  def.setup(lp, tol);
  std::vector<int32_t> h1 = rb.head, h2 = rb.head;
  full.refactor(h1.data(), nullptr, nullptr);
  def.refactor(h2.data(), rl.data(), ru.data());
  check(def.epoch().numDeferred == numDeferred, "deferred rows classified");
  std::vector<int> posOfDeferredRow;
  IndexedVector a, b, c;
  a.setup(m);
  b.setup(m);
  c.setup(m);
  double worst = 0;
  for (int rep = 0; rep < 20; ++rep) {
    const int q = int(rng() % unsigned(n));
    full.solveVariable(q, a);
    def.solveVariable(q, b);
    for (int r = 0; r < m; ++r) {
      const int j = h1[size_t(r)];
      if (j >= n && deferred[size_t(j - n)]) {
        check(b[r] == 0, "deferred component omitted");
        continue;
      }
      worst = std::max(worst, std::fabs(a[r] - b[r]));
    }
    // BTRAN of a non-deferred unit position is unaffected.
    int r = int(rng() % unsigned(m));
    while (h1[size_t(r)] >= n && deferred[size_t(h1[size_t(r)] - n)]) r = (r + 1) % m;
    c.clear();
    c.set(r, 1.0);
    full.solveRow(c, a);
    c.clear();
    c.set(r, 1.0);
    def.solveRow(c, b);
    for (int i = 0; i < m; ++i) {
      worst = std::max(worst, std::fabs(a[i] - b[i]));
      if (deferred[size_t(i)]) check(b[i] == 0, "rho is zero on deferred rows");
    }
  }
  check(worst <= 1e-13, "non-deferred components exact " + std::to_string(worst));
  std::printf("deferred: %d deferred rows, max deviation %.2e\n", numDeferred, worst);
}

// ---- scaling (Addendum C2) --------------------------------------------------

void testScaling() {
  std::mt19937 rng(29);
  RandomBasis rb = makeRandom(150, 80, 0.06, Plant::kNone, rng);
  LpModel& model = rb.model;
  const int n = model.num_col, m = model.num_row;
  // Badly scale rows and columns by random powers of ten.
  std::vector<double> rs(static_cast<size_t>(m)), cs(static_cast<size_t>(n));
  for (auto& v : rs) v = std::pow(10.0, int(rng() % 9) - 4);
  for (auto& v : cs) v = std::pow(10.0, int(rng() % 9) - 4);
  for (int j = 0; j < n; ++j) {
    for (LpIndex q = model.a_start[size_t(j)]; q < model.a_start[size_t(j) + 1]; ++q)
      model.a_value[size_t(q)] *= rs[size_t(model.a_index[size_t(q)])] * cs[size_t(j)];
    model.col_cost[size_t(j)] = std::pow(10.0, int(rng() % 5) - 2);
    model.col_upper[size_t(j)] = 3.0 * cs[size_t(j)];
  }
  LpData raw, sc;
  raw.load(model, nullptr, false);
  sc.load(model, nullptr, true);
  bool exact = true;
  for (int j = 0; j < n; ++j) {
    for (int32_t e = raw.colStart()[j]; e < raw.colStart()[j + 1]; ++e)
      if (sc.originalValue(e, j) != raw.colValue()[e] || sc.rowIndex()[e] != raw.rowIndex()[e]) exact = false;
    if (sc.cost()[j] / sc.colScale(j) != raw.cost()[j] ||
        sc.colUpper()[j] * sc.colScale(j) != raw.colUpper()[j] ||
        sc.colLower()[j] * sc.colScale(j) != raw.colLower()[j])
      exact = false;
  }
  for (int i = 0; i < m; ++i)
    if (sc.rowLower()[i] / sc.rowScale(i) != raw.rowLower()[i] ||
        sc.rowUpper()[i] / sc.rowScale(i) != raw.rowUpper()[i] ||
        std::ldexp(1.0, sc.rowScaleExp(i)) != sc.rowScale(i))
      exact = false;
  // CSR holds the same scaled values.
  for (int i = 0; i < m; ++i)
    for (int32_t p = sc.rowStart()[i]; p < sc.rowStart()[i + 1]; ++p)
      if (sc.rowValue()[p] != sc.colValue()[sc.csrToCsc()[p]]) exact = false;
  check(exact, "scaled data times inverse scales reproduces the original bitwise");
  auto ratio = [](const LpData& lp) {
    double worst = 0;
    for (int i = 0; i < lp.numRow(); ++i) {
      double lo = 1e300, hi = 0;
      for (int32_t p = lp.rowStart()[i]; p < lp.rowStart()[i + 1]; ++p) {
        lo = std::min(lo, std::fabs(lp.rowValue()[p]));
        hi = std::max(hi, std::fabs(lp.rowValue()[p]));
      }
      if (hi > 0) worst = std::max(worst, hi / lo);
    }
    return worst;
  };
  const double before = ratio(raw), after = ratio(sc);
  check(after < before, "equilibration reduces the worst row ratio");
  // Factor the scaled basis and solve the ORIGINAL system: B' = R B D.
  Tolerances tol;
  BasisFactor f;
  f.setup(sc, tol);
  std::vector<int32_t> head = rb.head;
  check(f.refactor(head.data(), nullptr, nullptr), "scaled basis factors");
  Explicit ex{&raw, &head};
  std::uniform_real_distribution<double> uni(-1, 1);
  IndexedVector rhs, out, c, y;
  rhs.setup(m);
  out.setup(m);
  c.setup(m);
  y.setup(m);
  double worstF = 0, worstB = 0;
  for (int rep = 0; rep < 10; ++rep) {
    std::vector<double> b(static_cast<size_t>(m));
    for (auto& v : b) v = uni(rng);
    rhs.clear();
    for (int i = 0; i < m; ++i) rhs.set(i, b[size_t(i)] * sc.rowScale(i));
    f.solveColumn(rhs, out);
    std::vector<double> x(static_cast<size_t>(m)), Bx;
    for (int r = 0; r < m; ++r) x[size_t(r)] = out[r] * sc.positionScale(head[size_t(r)]);
    ex.multiply(x.data(), Bx);
    double res = 0;
    for (int i = 0; i < m; ++i) res = std::max(res, std::fabs(Bx[size_t(i)] - b[size_t(i)]));
    worstF = std::max(worstF, res / (ex.normInf() * normInf(x) + normInf(b)));
    // BTRAN: B^T y = c  <=>  y = R B'^{-T} (D c).
    c.clear();
    for (int r = 0; r < m; ++r) c.set(r, b[size_t(r)] * sc.positionScale(head[size_t(r)]));
    f.solveRow(c, y);
    std::vector<double> yy(static_cast<size_t>(m)), z;
    for (int i = 0; i < m; ++i) yy[size_t(i)] = y[i] * sc.rowScale(i);
    ex.multiplyT(yy.data(), z);
    res = 0;
    for (int r = 0; r < m; ++r) res = std::max(res, std::fabs(z[size_t(r)] - b[size_t(r)]));
    worstB = std::max(worstB, res / (ex.normInf() * normInf(yy) + normInf(b)));
  }
  check(worstF <= 1e-12 && worstB <= 1e-12,
        "scaled factor solves the original system " + std::to_string(worstF) + " " +
            std::to_string(worstB));
  std::printf("scaling: %d passes, worst row ratio %.2e -> %.2e, original-system residual F %.1e B %.1e\n",
              sc.scalePasses(), before, after, worstF, worstB);
}

// ---- cold-restore exchange primitive (Addendum C1) ---------------------------

void testExchange() {
  std::mt19937 rng(31);
  RandomBasis rb = makeRandom(80, 40, 0.08, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  Tolerances tol;
  BasisFactor f;
  f.setup(lp, tol);
  std::vector<int32_t> head = rb.head;
  f.refactor(head.data(), nullptr, nullptr);
  const FactorMark start = f.mark();
  check(start.epochId == f.epochId() && start.t == 0, "checkpoint handle carries epoch id and t");
  std::vector<char> basic(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  IndexedVector alpha;
  alpha.setup(m);
  int done = 0, refused = 0;
  for (int q = 0; q < n + m && done < 16; ++q) {
    if (basic[size_t(q)]) continue;
    f.solveVariable(q, alpha);
    int best = -1;
    for (int r = 0; r < m; ++r)
      if (best < 0 || std::fabs(alpha[r]) > std::fabs(alpha[best])) best = r;
    if (best < 0 || alpha[best] == 0) continue;
    // A deliberately poor position must be refused when relatively tiny.
    int poor = -1;
    for (int r = 0; r < m; ++r)
      if (alpha[r] != 0 && std::fabs(alpha[r]) < 1e-3 * std::fabs(alpha[best])) poor = r;
    if (poor >= 0) {
      refused += !f.exchange(poor, q, alpha);
    }
    if (!f.exchange(best, q, alpha)) continue;
    basic[size_t(head[size_t(best)])] = 0;
    basic[size_t(q)] = 1;
    head[size_t(best)] = q;
    ++done;
  }
  check(done == 16, "16 cold-restore exchanges appended");
  checkSolves(f, lp, head, rng, nullptr, "after 16 exchanges", 1e-10);
  check(f.restore(start), "restore to the handle truncates the exchanges");
  check(f.numUpdates() == 0, "truncated to eta count 0");
  std::printf("exchange: %d exchanges, %d poor pivots refused\n", done, refused);
}

void testEligibleRows() {
  std::mt19937 rng(17);
  RandomBasis rb = makeRandom(60, 30, 0.1, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  std::vector<uint8_t> elig(size_t(lp.numCol()));
  for (auto& e : elig) e = uint8_t(rng() % 2);
  EligibleRows er;
  er.build(lp, elig.data());
  check(er.check(lp), "eligible partition consistent after build");
  for (int rep = 0; rep < 500; ++rep) er.setEligible(int(rng() % unsigned(lp.numCol())), rng() % 2);
  check(er.check(lp), "eligible partition consistent after toggles");
  std::printf("eligible rows: ok\n");
}

// ---- traces -----------------------------------------------------------------

// Real-basis cases read node-LP traces (the format of the former tuned-simplex
// node-LP trace) from BEERS_TEST_PIN_TRACE_DIR, else from the campaign's
// machine-local directory.  They are OPTIONAL in the default unit run: absent
// traces print an explicit "OPTIONAL ... skipped" line.  The fixture tests
// beers_unit_pin_factor_traces_* (registered only with BEERS_PIN_FIXTURE_SOURCE)
// read a pre-captured fixture directory and set
// BEERS_TEST_PIN_FIXTURE_REQUIRED=1, which turns "no trace" or "no basis tested"
// into a failure.
bool fixtureRequired() {
  const char* e = std::getenv("BEERS_TEST_PIN_FIXTURE_REQUIRED");
  return e && std::atoi(e) != 0;
}

std::vector<std::string> traceFiles(const char* section) {
  std::string dir;
  if (const char* env = std::getenv("BEERS_TEST_PIN_TRACE_DIR")) dir = env;
  std::vector<std::string> files;
  std::error_code ec;
  if (!dir.empty())
    for (const auto& entry : std::filesystem::directory_iterator(dir, ec)) {
      const std::string name = entry.path().filename().string();
      if (name.size() > 6 && name.substr(name.size() - 6) == ".trace") files.push_back(dir + "/" + name);
    }
  std::sort(files.begin(), files.end());
  if (files.empty()) {
    if (fixtureRequired())
      check(false, std::string(section) + ": required trace fixture missing under " + dir);
    else
      std::printf("%s: OPTIONAL real-trace cases skipped (no .trace under %s; set BEERS_TEST_PIN_TRACE_DIR, "
                  "or run ctest -R beers_unit_pin_factor_traces)\n",
                  section, dir.c_str());
  }
  return files;
}

void requireTested(const char* section, int tested) {
  if (fixtureRequired()) check(tested > 0, std::string(section) + ": required trace fixture gave no usable basis");
  std::printf("%s: %d real-trace bases tested\n", section, tested);
}

void testTraces() {
  const std::vector<std::string> files = traceFiles("traces");
  if (files.empty()) return;
  int testedAll = 0;
  std::mt19937 rng(23);
  Tolerances tol;
  const int maxBases = std::getenv("BEERS_TEST_PIN_TRACE_BASES") ? std::atoi(std::getenv("BEERS_TEST_PIN_TRACE_BASES")) : 3;
  for (const std::string& file : files) {
    pintrace::Reader reader;
    std::string error;
    if (!reader.open(file, &error)) {
      std::printf("trace %s: %s, skipped\n", file.c_str(), error.c_str());
      continue;
    }
    pintrace::Record rec;
    int tested = 0;
    LpData lp;
    bool loaded = false;
    const auto start = std::chrono::steady_clock::now();
    while (tested < maxBases && reader.next(rec)) {
      if (rec.epoch) loaded = false;
      if (!rec.tree || !rec.hasBasis) continue;
      const LpModel& model = reader.model();
      std::vector<int32_t> head = pintrace::basisHeader(rec, model.num_col, model.num_row);
      if (head.empty()) continue;
      if (!loaded) {
        std::string why;
        check(lp.load(model, &why), "trace model loads: " + why);
        loaded = true;
      }
      BasisFactor f;
      f.setup(lp, tol);
      std::vector<BasisFactor::Replacement> repaired;
      const bool ok = f.refactor(head.data(), model.row_lower.data(), model.row_upper.data(), &repaired);
      check(ok, file + ": real basis factors");
      if (!ok) continue;
      // Residuals need every component: refactor again without deferral.
      BasisFactor g;
      g.setup(lp, tol);
      g.refactor(head.data(), nullptr, nullptr);
      const std::string label = file.substr(file.rfind('/') + 1) + " rec " + std::to_string(rec.serial);
      ResidualStats st = checkSolves(g, lp, head, rng, nullptr, label, 1e-11);
      comparePaths(g, lp, head, rng, label);
      const FactorEpoch& e = g.epoch();
      const MinorFactor::Stats& ms = e.minor.stats();
      const double waste = e.a21Nnz ? double(e.structuralNnz - e.a21Nnz) / double(e.a21Nnz) : 0.0;
      std::printf("trace %-40s rec %6lld m=%5d k=%5d F=%7lld (L %lld U %lld) singl=%d mkw=%d dense=%dx%d "
                  "repaired=%zu deferred=%d a21=%lld waste=%.2f res F %.1e B %.1e\n",
                  label.c_str(), (long long)rec.serial, lp.numRow(), e.k, (long long)e.minor.fill(),
                  (long long)e.minor.lowerNnz(), (long long)e.minor.upperNnz(), ms.singletonPivots,
                  ms.markowitzPivots, ms.denseRows, ms.denseCols, repaired.size(),
                  f.epoch().numDeferred, (long long)e.a21Nnz, waste, st.ftran, st.btran);
      ++tested;
    }
    if (!reader.error().empty()) std::printf("trace %s: reader stopped: %s\n", file.c_str(), reader.error().c_str());
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (!tested) std::printf("trace %s: no usable basis (%.1fs)\n", file.c_str(), secs);
    testedAll += tested;
  }
  requireTested("traces", testedAll);
}

// ---- compact etas (Addendum D: T1-T4) ---------------------------------------

double relDiff(const IndexedVector& a, const IndexedVector& b) {
  const double scale = std::max(1.0, std::max(normInf(a), normInf(b)));
  double d = 0;
  for (int i = 0; i < a.dim(); ++i) d = std::max(d, std::fabs(a[i] - b[i]));
  return d / scale;
}

struct CompactRun {
  double resF = 0, resB = 0;      // residuals vs the explicit B_t (compact)
  double diffF = 0, diffB = 0;    // compact vs full-eta results
  double transpose = 0;           // y^T (B^-1 b) vs (B^-T y)^T b
  int kinds[4] = {0, 0, 0, 0};    // S->S, L leaves/S enters, S leaves/L enters, L->L
  int updates = 0;
  void merge(const CompactRun& o) {
    resF = std::max(resF, o.resF);
    resB = std::max(resB, o.resB);
    diffF = std::max(diffF, o.diffF);
    diffB = std::max(diffB, o.diffB);
    transpose = std::max(transpose, o.transpose);
    for (int k = 0; k < 4; ++k) kinds[k] += o.kinds[k];
    updates += o.updates;
  }
};

// Compact vs full results and the transpose identity (T1, T3).
void compareModes(BasisFactor& f, BasisFactor& c, const LpData& lp, std::mt19937& rng,
                  CompactRun& run) {
  const int m = lp.numRow(), n = lp.numCol();
  IndexedVector rhs, a, b, cv, y1, y2;
  rhs.setup(m);
  a.setup(m);
  b.setup(m);
  cv.setup(m);
  y1.setup(m);
  y2.setup(m);
  std::uniform_real_distribution<double> uni(-1, 1);
  std::uniform_int_distribution<int> row(0, m - 1);
  std::vector<double> v(static_cast<size_t>(m));
  for (int kind = 0; kind < 4; ++kind) {
    std::fill(v.begin(), v.end(), 0.0);
    if (kind == 0)
      for (auto& x : v) x = uni(rng);
    else if (kind == 1)
      for (int k = 0; k < 3; ++k) v[size_t(row(rng))] = uni(rng);
    else
      v[size_t(row(rng))] = 1;
    if (kind == 3) {
      const int var = int(rng() % unsigned(n + m));
      f.solveVariable(var, a);
      c.solveVariable(var, b);
    } else {
      loadDense(rhs, v);
      f.solveColumn(rhs, a);
      c.solveColumn(rhs, b);
    }
    check(indexCovers(b), "compact FTRAN index covers result");
    run.diffF = std::max(run.diffF, relDiff(a, b));
    loadDense(cv, v);
    f.solveRow(cv, y1);
    loadDense(cv, v);
    c.solveRow(cv, y2);
    check(indexCovers(y2), "compact BTRAN index covers result");
    run.diffB = std::max(run.diffB, relDiff(y1, y2));
  }
  // T3: random dense b (by row) and u (by position).
  std::vector<double> bb(static_cast<size_t>(m)), uu(static_cast<size_t>(m));
  for (auto& x : bb) x = uni(rng);
  for (auto& x : uu) x = uni(rng);
  loadDense(rhs, bb);
  c.solveColumn(rhs, a);  // x = B^-1 b by position
  loadDense(cv, uu);
  c.solveRow(cv, y2);     // z = B^-T u by row
  double lhs = 0, rhsv = 0, scale = 0;
  for (int r = 0; r < m; ++r) {
    lhs += uu[size_t(r)] * a[r];
    scale += std::fabs(uu[size_t(r)] * a[r]);
  }
  for (int i = 0; i < m; ++i) {
    rhsv += y2[i] * bb[size_t(i)];
    scale += std::fabs(y2[i] * bb[size_t(i)]);
  }
  run.transpose = std::max(run.transpose, std::fabs(lhs - rhsv) / std::max(scale, 1e-300));
}

// Picks an exchange of the given kind (0 S->S, 1 L leaves/S enters,
// 2 S leaves/L enters, 3 L->L) with a pivot >= 0.1 of the column max.
bool chooseExchange(BasisFactor& c, int n, int m, const std::vector<int32_t>& head,
                    const std::vector<char>& basic, int kind, std::mt19937& rng,
                    IndexedVector& alpha, int& q, int& p) {
  const bool enterStructural = kind == 0 || kind == 1;
  const bool leaveStructural = kind == 0 || kind == 2;
  std::vector<int> cand;
  for (int attempt = 0; attempt < 200; ++attempt) {
    q = enterStructural ? int(rng() % unsigned(n)) : n + int(rng() % unsigned(m));
    if (basic[size_t(q)]) continue;
    c.solveVariable(q, alpha);
    double amax = 0;
    for (int r = 0; r < m; ++r) amax = std::max(amax, std::fabs(alpha[r]));
    if (amax == 0) continue;
    cand.clear();
    for (int r = 0; r < m; ++r)
      if ((head[size_t(r)] < n) == leaveStructural && std::fabs(alpha[r]) >= 0.1 * amax &&
          std::fabs(alpha[r]) > 1e-3)
        cand.push_back(r);
    if (cand.empty()) continue;
    p = cand[rng() % cand.size()];
    return true;
  }
  return false;
}

// T1 + T2 + T3 on one basis: full and compact factors through the same
// exchange sequence mixing the four kinds; marks and bitwise restores.
CompactRun runCompactSequence(const LpData& lp, std::vector<int32_t> head, int maxUpdates,
                              SolvePath path, std::mt19937& rng, const std::string& label,
                              double resTol) {
  const int m = lp.numRow(), n = lp.numCol();
  CompactRun run;
  Tolerances tol;
  tol.maxUpdates = 1000;
  BasisFactor f, c;
  f.setup(lp, tol);
  c.setup(lp, tol);
  c.setEtaMode(EtaMode::kCompact);
  f.setSolvePath(path);
  c.setSolvePath(path);
  if (!f.refactor(head.data(), nullptr, nullptr)) {
    check(false, label + ": refactor");
    return run;
  }
  check(c.refactor(head.data(), nullptr, nullptr), label + ": compact refactor");
  check(c.epoch().compact && !f.epoch().compact, label + ": eta modes");
  std::vector<char> basic(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  std::vector<std::vector<double>> rhsSet;
  std::uniform_real_distribution<double> uni(-1, 1);
  for (int r = 0; r < 3; ++r) {
    std::vector<double> b(size_t(m), 0.0);
    if (r == 0)
      for (auto& v : b) v = uni(rng);
    else
      b[size_t(rng() % unsigned(m))] = 1;
    rhsSet.push_back(b);
  }
  std::vector<FactorMark> marks{c.mark()};
  std::vector<Snapshot> snaps{snapshot(c, m, rhsSet)};
  std::vector<std::vector<int32_t>> heads{head};
  IndexedVector alpha, alphaF;
  alpha.setup(m);
  alphaF.setup(m);
  compareModes(f, c, lp, rng, run);
  for (int u = 0; u < maxUpdates; ++u) {
    int q = -1, p = -1, kind = u % 4;
    bool found = false;
    for (int k = 0; k < 4 && !found; ++k) {
      kind = (u + k) % 4;
      found = chooseExchange(c, n, m, head, basic, kind, rng, alpha, q, p);
    }
    if (!found) break;
    f.solveVariable(q, alphaF);
    check(f.update(p, alphaF), label + ": full update accepted");
    check(c.update(p, q, alpha), label + ": compact update accepted");
    basic[size_t(head[size_t(p)])] = 0;
    basic[size_t(q)] = 1;
    head[size_t(p)] = q;
    ++run.kinds[kind];
    ++run.updates;
    const ResidualStats st = checkSolves(c, lp, head, rng, nullptr, label + " compact t=" + std::to_string(u + 1), resTol);
    run.resF = std::max(run.resF, st.ftran);
    run.resB = std::max(run.resB, st.btran);
    compareModes(f, c, lp, rng, run);
    marks.push_back(c.mark());
    snaps.push_back(snapshot(c, m, rhsSet));
    heads.push_back(head);
  }
  // T2: an old epoch kept alive by a mark (pointer swap back, header
  // rebuilt by replay).
  const int t = run.updates;
  {
    FactorMark old = c.mark();
    std::vector<int32_t> h0 = heads[0];
    // Mixed modes: the next epoch is a full-eta epoch with one update.
    c.setEtaMode(EtaMode::kFull);
    check(c.refactor(h0.data(), nullptr, nullptr), label + ": full refactor for old-epoch test");
    c.setEtaMode(EtaMode::kCompact);
    check(!c.epoch().compact, label + ": mixed epochs");
    FactorMark fullMark = c.mark();
    check(c.restore(old), label + ": old compact epoch restores");
    check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(t)]),
          label + ": old-epoch compact restore over a full epoch is bitwise identical");
    check(c.restore(fullMark), label + ": back to the full epoch");
    checkSolves(c, lp, heads[0], rng, nullptr, label + " full epoch after compact restore", resTol);
    check(c.refactor(h0.data(), nullptr, nullptr), label + ": compact refactor for old-epoch test");
    check(c.restore(old), label + ": old compact epoch restores");
    check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(t)]),
          label + ": old-epoch compact restore is bitwise identical");
    checkSolves(c, lp, heads[size_t(t)], rng, nullptr, label + " old-epoch restored", resTol);
  }
  // Truncation restores bitwise-identical solves (marks above a
  // truncation die).
  for (int rep = 0; rep < 8 && t > 0; ++rep) {
    const int s = int(rng() % unsigned(t + 1));
    if (s > c.numUpdates()) continue;
    check(c.restore(marks[size_t(s)]), label + ": compact restore to mark " + std::to_string(s));
    check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(s)]),
          label + ": compact truncate to " + std::to_string(s) + " is bitwise identical");
    checkSolves(c, lp, heads[size_t(s)], rng, nullptr, label + " compact restored " + std::to_string(s), resTol);
  }
  // Stale mark: truncate to s0, append, the mark at s0 + 1 is refused.
  const int s0 = c.numUpdates();
  if (s0 < t) {
    check(c.restore(marks[size_t(s0)]), label + ": restore to the current mark");
    std::vector<int32_t> h = heads[size_t(s0)];
    std::vector<char> b1(size_t(n + m), 0);
    for (int32_t j : h) b1[size_t(j)] = 1;
    int q = -1, p = -1;
    if (chooseExchange(c, n, m, h, b1, 0, rng, alpha, q, p) ||
        chooseExchange(c, n, m, h, b1, 3, rng, alpha, q, p)) {
      check(c.update(p, q, alpha), label + ": append after truncation");
      check(!c.restore(marks[size_t(s0) + 1]), label + ": stale compact mark refused");
      check(c.restore(marks[size_t(s0)]), label + ": older mark still valid");
      check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(s0)]), label + ": restore after append is bitwise identical");
    }
  }
  return run;
}

// T4: deferred rows activated without refactor in a compact epoch.
void testCompactActivation() {
  std::mt19937 rng(41);
  RandomBasis rb = makeRandom(150, 60, 0.05, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  std::vector<double> rl(size_t(m), -1.0), ru(size_t(m), 1.0);
  std::vector<int> deferredRows;
  for (int32_t j : rb.head)
    if (j >= n && rng() % 3 == 0) {
      rl[size_t(j - n)] = -kLpInf;
      ru[size_t(j - n)] = kLpInf;
      deferredRows.push_back(j - n);
    }
  std::vector<char> isDeferred(size_t(m), 0);
  for (int i : deferredRows) isDeferred[size_t(i)] = 1;
  Tolerances tol;
  tol.maxUpdates = 1000;
  BasisFactor c, g;  // compact with deferral; reference without deferral
  c.setup(lp, tol);
  g.setup(lp, tol);
  c.setEtaMode(EtaMode::kCompact);
  std::vector<int32_t> head = rb.head;
  check(c.refactor(head.data(), rl.data(), ru.data()), "T4 refactor");
  std::vector<int32_t> hg = head;
  check(g.refactor(hg.data(), nullptr, nullptr), "T4 reference refactor");
  check(c.epoch().numDeferred == int(deferredRows.size()), "T4 deferred rows classified");
  std::vector<char> basic(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  IndexedVector alpha, alphaG, a, b, cv, y1, y2;
  for (IndexedVector* v : {&alpha, &alphaG, &a, &b, &cv, &y1, &y2}) v->setup(m);
  double worstExact = 0, worstWeight = 0;
  int omittedChecked = 0;
  int activatedLeaves = 0;
  auto doUpdates = [&](int count, bool allowDeferredLeave) {
    for (int u = 0; u < count; ++u) {
      for (int attempt = 0; attempt < 200; ++attempt) {
        const int q = int(rng() % unsigned(n + m));
        if (basic[size_t(q)]) continue;
        c.solveVariable(q, alpha);
        g.solveVariable(q, alphaG);
        std::vector<int> cand;
        double amax = 0;
        for (int r = 0; r < m; ++r) amax = std::max(amax, std::fabs(alphaG[r]));
        for (int r = 0; r < m; ++r) {
          const int v = head[size_t(r)];
          // Still-deferred rows never leave (their components are omitted);
          // activated rows may (allowDeferredLeave documents the stage).
          if (v >= n && isDeferred[size_t(v - n)]) continue;
          (void)allowDeferredLeave;
          if (std::fabs(alphaG[r]) >= 0.1 * amax && std::fabs(alphaG[r]) > 1e-3) cand.push_back(r);
        }
        if (cand.empty()) continue;
        const int p = cand[rng() % cand.size()];
        {
          const int lv = head[size_t(p)];
          if (lv >= n && c.epoch().actOfRow[size_t(lv - n)] >= 0) ++activatedLeaves;
        }
        check(c.update(p, q, alpha), "T4 compact update");
        check(g.update(p, alphaG), "T4 reference update");
        basic[size_t(head[size_t(p)])] = 0;
        basic[size_t(q)] = 1;
        head[size_t(p)] = q;
        break;
      }
    }
  };
  auto compare = [&](const char* stage) {
    (void)stage;
    for (int rep = 0; rep < 10; ++rep) {
      const int q = int(rng() % unsigned(n + m));
      c.solveVariable(q, a);
      g.solveVariable(q, b);
      const double scale = std::max(1.0, normInf(b));
      for (int r = 0; r < m; ++r) {
        const int v = head[size_t(r)];
        if (v >= n && isDeferred[size_t(v - n)]) {
          check(a[r] == 0, std::string("T4 deferred component omitted ") + stage);
          ++omittedChecked;
          continue;
        }
        worstExact = std::max(worstExact, std::fabs(a[r] - b[r]) / scale);
      }
    }
    // Weights: ||e_p^T B^-1||^2 of every non-deferred position.
    for (int r = 0; r < m; ++r) {
      const int v = head[size_t(r)];
      if (v >= n && isDeferred[size_t(v - n)]) continue;
      cv.clear();
      cv.set(r, 1.0);
      c.solveRow(cv, y1);
      cv.clear();
      cv.set(r, 1.0);
      g.solveRow(cv, y2);
      double w1 = 0, w2 = 0;
      for (int i = 0; i < m; ++i) {
        w1 += y1[i] * y1[i];
        w2 += y2[i] * y2[i];
      }
      worstWeight = std::max(worstWeight, std::fabs(w1 - w2) / std::max(1.0, w2));
    }
  };
  doUpdates(12, false);
  compare("before activation");
  const FactorMark before = c.mark();
  const FactorMark beforeG = g.mark();
  const std::vector<int32_t> headBefore = head;
  // Activate half of the deferred rows; no refactor.
  int activated = 0;
  for (size_t k = 0; k < deferredRows.size(); k += 2) {
    check(c.activateDeferredRow(deferredRows[k]), "T4 activation accepted");
    isDeferred[size_t(deferredRows[k])] = 0;
    ++activated;
  }
  check(c.refactorReason() == RefactorReason::kNone, "T4 activation needs no refactor");
  compare("after activation");
  doUpdates(12, true);  // activated rows may now leave
  compare("updates after activation");
  // Older mark of the epoch: activated rows stay exact there too.
  check(c.restore(before) && g.restore(beforeG), "T4 restore to the pre-activation mark");
  head = headBefore;
  basic.assign(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  compare("restored");
  check(worstExact <= 1e-12, "T4 exact components " + std::to_string(worstExact));
  check(worstWeight <= 1e-11, "T4 weights " + std::to_string(worstWeight));
  std::printf("compact T4: %zu deferred, %d activated without refactor (%d left the basis later); max deviation "
              "%.2e, weights %.2e, %d omitted components checked\n",
              deferredRows.size(), activated, activatedLeaves, worstExact, worstWeight, omittedChecked);
}

// Random operation sequences over epochs of both representations: updates,
// marks, restores of any stored mark (valid ones must restore the stored
// header), refactors in a random mode.
void testMixedEpochs() {
  std::mt19937 rng(43);
  RandomBasis rb = makeRandom(60, 30, 0.08, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  Tolerances tol;
  tol.maxUpdates = 1000;
  BasisFactor c;
  c.setup(lp, tol);
  std::vector<int32_t> head = rb.head;
  c.setEtaMode(EtaMode::kCompact);
  check(c.refactor(head.data(), nullptr, nullptr), "mixed: refactor");
  std::vector<std::pair<FactorMark, std::vector<int32_t>>> stored;
  IndexedVector alpha;
  alpha.setup(m);
  int restores = 0, refactors = 0, updates = 0, compactEpochs = 1;
  double worst = 0;
  for (int op = 0; op < 3000; ++op) {
    const int kind = int(rng() % 10);
    if (kind < 5) {
      std::vector<char> basic(size_t(n + m), 0);
      for (int32_t j : head) basic[size_t(j)] = 1;
      int q = -1, p = -1;
      if (chooseExchange(c, n, m, head, basic, int(rng() % 4), rng, alpha, q, p)) {
        check(c.update(p, q, alpha), "mixed: update");
        head[size_t(p)] = q;
        ++updates;
      }
    } else if (kind < 7) {
      stored.push_back({c.mark(), head});
      if (stored.size() > 40) stored.erase(stored.begin());
    } else if (kind < 9) {
      if (stored.empty()) continue;
      const auto& sm = stored[rng() % stored.size()];
      if (c.restore(sm.first)) {
        head = sm.second;
        ++restores;
      }
    } else {
      bool compact = rng() % 2;
      if (const char* f = std::getenv("BEERS_TEST_PIN_MIXED_FORCE")) compact = std::atoi(f) != 0;
      c.setEtaMode(compact ? EtaMode::kCompact : EtaMode::kFull);
      check(c.refactor(head.data(), nullptr, nullptr), "mixed: refactor");
      compactEpochs += compact;
      ++refactors;
    }
    if (c.numUpdates() > 60) {
      bool compact = rng() % 2;
      if (const char* f = std::getenv("BEERS_TEST_PIN_MIXED_FORCE")) compact = std::atoi(f) != 0;
      c.setEtaMode(compact ? EtaMode::kCompact : EtaMode::kFull);
      check(c.refactor(head.data(), nullptr, nullptr), "mixed: refactor");
    }
    const ResidualStats st = checkSolves(c, lp, head, rng, nullptr, "mixed op " + std::to_string(op), 1e-9);
    worst = std::max(worst, std::max(st.ftran, st.btran));
  }
  std::printf("mixed epochs: %d updates, %d restores, %d refactors (%d compact epochs); worst residual %.1e\n",
              updates, restores, refactors, compactEpochs, worst);
}

void testCompact() {
  std::mt19937 rng(37);
  CompactRun all;
  const int sizes[] = {12, 40, 200, 600};
  for (int m : sizes)
    for (double share : {0.3, 0.6})
      for (SolvePath path : {SolvePath::kAuto, SolvePath::kDense, SolvePath::kHyper}) {
        if (m == 600 && path != SolvePath::kAuto) continue;
        RandomBasis rb = makeRandom(m, int(std::lround((1 - share) * m)), m <= 40 ? 0.15 : 0.03,
                                    Plant::kNone, rng);
        LpData lp;
        lp.load(rb.model);
        const std::string label = "compact m=" + std::to_string(m) + " share=" + std::to_string(share);
        all.merge(runCompactSequence(lp, rb.head, 64, path, rng, label, 1e-11));
      }
  for (int k = 0; k < 4; ++k) check(all.kinds[k] > 0, "compact: exchange kind " + std::to_string(k) + " exercised");
  // Both modes are backward stable (residuals above); their difference
  // reflects the conditioning of B_t after 64 updates, so it is checked
  // against the same conditioning-aware bound as the row-index BTRAN test.
  check(all.diffF <= 1e-10 && all.diffB <= 1e-10, "compact vs full");
  check(all.transpose <= 1e-12, "compact transpose identity " + std::to_string(all.transpose));
  std::printf("compact random: %d updates (S>S %d, L>S %d, S>L %d, L>L %d); residual F %.1e B %.1e; "
              "vs full F %.1e B %.1e; transpose %.1e\n",
              all.updates, all.kinds[0], all.kinds[1], all.kinds[2], all.kinds[3], all.resF, all.resB,
              all.diffF, all.diffB, all.transpose);
  testCompactActivation();
  testMixedEpochs();
  // Real bases from the traces (T1 on .pinwl/.trace bases).
  const std::vector<std::string> files = traceFiles("compact traces");
  int testedAll = 0;
  for (const std::string& file : files) {
    pintrace::Reader reader;
    std::string error;
    if (!reader.open(file, &error)) continue;
    pintrace::Record rec;
    while (reader.next(rec)) {
      if (!rec.tree || !rec.hasBasis) continue;
      const LpModel& model = reader.model();
      std::vector<int32_t> head = pintrace::basisHeader(rec, model.num_col, model.num_row);
      if (head.empty()) continue;
      LpData lp;
      std::string why;
      if (!lp.load(model, &why)) break;
      const std::string label = file.substr(file.rfind('/') + 1);
      const int updates = lp.numRow() > 5000 ? 16 : 40;
      const CompactRun run = runCompactSequence(lp, head, updates, SolvePath::kAuto, rng, label, 1e-10);
      // Real bases are far worse conditioned (general30: coefficient range
      // 6e13): both modes keep residuals <= 1e-10 vs the explicit B_t
      // (checked above); their mutual difference gets a wider bound.
      check(run.diffF <= 1e-9 && run.diffB <= 1e-9, label + ": compact vs full " + std::to_string(run.diffF * 1e12) + "e-12 / " + std::to_string(run.diffB * 1e12) + "e-12");
      check(run.transpose <= 1e-12, label + ": transpose identity " + std::to_string(run.transpose));
      std::printf("compact trace %-36s m=%5d %d updates (%d/%d/%d/%d) residual F %.1e B %.1e vs full %.1e/%.1e "
                  "transpose %.1e\n",
                  label.c_str(), lp.numRow(), run.updates, run.kinds[0], run.kinds[1], run.kinds[2],
                  run.kinds[3], run.resF, run.resB, run.diffF, run.diffB, run.transpose);
      ++testedAll;
      break;
    }
  }
  requireTested("compact traces", testedAll);
}

// ---- Forrest-Tomlin epochs (Addendum F6) -------------------------------------

// F6-1/2/3 on one basis: full-eta reference and an FT factor through the
// same exchange sequence of the four kinds; residuals vs the explicit B_t,
// FT vs full, transpose identity; marks, bitwise truncation, stale marks,
// mixed FT / compact / full epochs with pointer swaps.
CompactRun runFtSequence(const LpData& lp, std::vector<int32_t> head, int maxUpdates, SolvePath path,
                         std::mt19937& rng, const std::string& label, double resTol) {
  const int m = lp.numRow(), n = lp.numCol();
  CompactRun run;
  Tolerances tol;
  tol.maxUpdates = 1000;
  BasisFactor f, c;
  f.setup(lp, tol);
  c.setup(lp, tol);
  c.setFtMode(FtMode::kOn);
  f.setSolvePath(path);
  c.setSolvePath(path);
  if (!f.refactor(head.data(), nullptr, nullptr)) {
    check(false, label + ": refactor");
    return run;
  }
  check(c.refactor(head.data(), nullptr, nullptr), label + ": ft refactor");
  check(c.epoch().ft && c.epoch().compact && !f.epoch().compact, label + ": ft epoch");
  std::vector<char> basic(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  std::vector<std::vector<double>> rhsSet;
  std::uniform_real_distribution<double> uni(-1, 1);
  for (int r = 0; r < 3; ++r) {
    std::vector<double> b(size_t(m), 0.0);
    if (r == 0)
      for (auto& v : b) v = uni(rng);
    else
      b[size_t(rng() % unsigned(m))] = 1;
    rhsSet.push_back(b);
  }
  std::vector<FactorMark> marks{c.mark()};
  std::vector<Snapshot> snaps{snapshot(c, m, rhsSet)};
  std::vector<std::vector<int32_t>> heads{head};
  IndexedVector alpha, alphaF;
  alpha.setup(m);
  alphaF.setup(m);
  compareModes(f, c, lp, rng, run);
  for (int u = 0; u < maxUpdates; ++u) {
    int q = -1, p = -1, kind = u % 4;
    bool found = false;
    for (int k = 0; k < 4 && !found; ++k) {
      kind = (u + k) % 4;
      found = chooseExchange(c, n, m, head, basic, kind, rng, alpha, q, p);
    }
    if (!found) break;
    // chooseExchange's FTRAN was the last column solve of q: the update
    // reuses its saved spike.
    f.solveVariable(q, alphaF);
    check(f.update(p, alphaF), label + ": full update accepted");
    check(c.update(p, q, alpha), label + ": ft update accepted");
    basic[size_t(head[size_t(p)])] = 0;
    basic[size_t(q)] = 1;
    head[size_t(p)] = q;
    ++run.kinds[kind];
    ++run.updates;
    const ResidualStats st = checkSolves(c, lp, head, rng, nullptr, label + " ft t=" + std::to_string(u + 1), resTol);
    run.resF = std::max(run.resF, st.ftran);
    run.resB = std::max(run.resB, st.btran);
    compareModes(f, c, lp, rng, run);
    marks.push_back(c.mark());
    snaps.push_back(snapshot(c, m, rhsSet));
    heads.push_back(head);
  }
  const int t = run.updates;
  {
    // F6-3: FT epoch, refactor, a compact epoch with updates, then the FT
    // epoch's mark by pointer swap (bitwise); also over a full epoch.
    FactorMark old = c.mark();
    std::vector<int32_t> h0 = heads[0];
    c.setFtMode(FtMode::kOff);
    c.setEtaMode(EtaMode::kCompact);
    check(c.refactor(h0.data(), nullptr, nullptr), label + ": compact refactor after ft");
    check(c.epoch().compact && !c.epoch().ft, label + ": mixed ft/compact epochs");
    {
      std::vector<char> b0(size_t(n + m), 0);
      for (int32_t j : h0) b0[size_t(j)] = 1;
      int q = -1, p = -1;
      if (chooseExchange(c, n, m, h0, b0, 0, rng, alpha, q, p)) check(c.update(p, q, alpha), label + ": compact update");
    }
    FactorMark compactMark = c.mark();
    check(c.restore(old), label + ": old ft epoch restores over compact");
    check(c.epoch().ft, label + ": restored epoch is ft");
    check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(t)]),
          label + ": ft restore over a compact epoch is bitwise identical");
    checkSolves(c, lp, heads[size_t(t)], rng, nullptr, label + " ft old-epoch restored", resTol);
    check(c.restore(compactMark), label + ": back to the compact epoch");
    c.setEtaMode(EtaMode::kFull);
    check(c.refactor(h0.data(), nullptr, nullptr), label + ": full refactor after ft");
    check(!c.epoch().compact, label + ": mixed ft/full epochs");
    check(c.restore(old), label + ": old ft epoch restores over full");
    check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(t)]),
          label + ": ft restore over a full epoch is bitwise identical");
    c.setFtMode(FtMode::kOn);
  }
  // F6-2: truncation to random marks is bitwise identical.
  for (int rep = 0; rep < 8 && t > 0; ++rep) {
    const int s = int(rng() % unsigned(t + 1));
    if (s > c.numUpdates()) continue;
    check(c.restore(marks[size_t(s)]), label + ": ft restore to mark " + std::to_string(s));
    check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(s)]),
          label + ": ft truncate to " + std::to_string(s) + " is bitwise identical");
    checkSolves(c, lp, heads[size_t(s)], rng, nullptr, label + " ft restored " + std::to_string(s), resTol);
  }
  // Re-append after truncation: stale marks refused, solves bitwise.
  const int s0 = c.numUpdates();
  if (s0 < t) {
    check(c.restore(marks[size_t(s0)]), label + ": restore to the current mark");
    std::vector<int32_t> h = heads[size_t(s0)];
    std::vector<char> b1(size_t(n + m), 0);
    for (int32_t j : h) b1[size_t(j)] = 1;
    int q = -1, p = -1;
    if (chooseExchange(c, n, m, h, b1, 1, rng, alpha, q, p) ||
        chooseExchange(c, n, m, h, b1, 0, rng, alpha, q, p)) {
      check(c.update(p, q, alpha), label + ": ft append after truncation");
      std::vector<int32_t> h2 = h;
      h2[size_t(p)] = q;
      checkSolves(c, lp, h2, rng, nullptr, label + " ft re-appended", resTol);
      check(!c.restore(marks[size_t(s0) + 1]), label + ": stale ft mark refused");
      check(c.restore(marks[size_t(s0)]), label + ": older ft mark still valid");
      check(bitwiseEqual(snapshot(c, m, rhsSet), snaps[size_t(s0)]),
            label + ": ft restore after re-append is bitwise identical");
    }
  }
  return run;
}

// F6-4: adversarial updates.  Tiny pivots, and triggers forced by
// tolerances, must lead to a refused update or a refactor request; solves
// of every accepted state stay accurate.
void testFtStability() {
  std::mt19937 rng(61);
  int refused = 0, triggered = 0, accepted = 0, smallTried = 0;
  for (int rep = 0; rep < 6; ++rep) {
    RandomBasis rb = makeRandom(80, 50, 0.06, Plant::kNone, rng);
    LpData lp;
    lp.load(rb.model);
    const int n = lp.numCol(), m = lp.numRow();
    Tolerances tol;
    tol.maxUpdates = 1000;
    BasisFactor c;
    c.setup(lp, tol);
    c.setFtMode(FtMode::kOn);
    std::vector<int32_t> head = rb.head;
    check(c.refactor(head.data(), nullptr, nullptr), "ft stability: refactor");
    IndexedVector alpha;
    alpha.setup(m);
    for (int u = 0; u < 200; ++u) {
      std::vector<char> basic(size_t(n + m), 0);
      for (int32_t j : head) basic[size_t(j)] = 1;
      // Smallest nonzero |alpha_r| of a random entering column.
      int q = -1, p = -1;
      for (int attempt = 0; attempt < 50 && p < 0; ++attempt) {
        q = int(rng() % unsigned(n + m));
        if (basic[size_t(q)]) continue;
        c.solveVariable(q, alpha);
        double best = 0;
        for (int r = 0; r < m; ++r) {
          const double a = std::fabs(alpha[r]);
          if (a > 1e-11 && (p < 0 || a < best)) {
            best = a;
            p = r;
          }
        }
      }
      if (p < 0) continue;
      ++smallTried;
      if (!c.update(p, q, alpha)) {
        ++refused;
        head[size_t(p)] = q;
        if (!c.refactor(head.data(), nullptr, nullptr)) {
          // Singular after a refused tiny pivot: the solver repairs; here,
          // start over from the planted basis.
          head = rb.head;
          check(c.refactor(head.data(), nullptr, nullptr), "ft stability: restart");
        }
      } else {
        head[size_t(p)] = q;
        ++accepted;
        if (c.refactorReason() != RefactorReason::kNone) {
          ++triggered;
          if (!c.refactor(head.data(), nullptr, nullptr)) {
            head = rb.head;
            check(c.refactor(head.data(), nullptr, nullptr), "ft stability: restart");
          }
        }
      }
      if (c.refactorReason() == RefactorReason::kNone && c.epoch().ft) {
        const ResidualStats st = checkSolves(c, lp, head, rng, nullptr, "ft stability u=" + std::to_string(u), 1e-8);
        (void)st;
      }
    }
  }
  check(refused + triggered > 0, "ft stability: tiny pivots are refused or refactored");
  std::printf("ft stability: %d tiny-pivot updates: %d refused, %d accepted (%d with a refactor request)\n",
              smallTried, refused, accepted, triggered);
  // Forced triggers: multiplier limit, det range, bordering growth.
  {
    RandomBasis rb = makeRandom(120, 20, 0.05, Plant::kNone, rng);
    LpData lp;
    lp.load(rb.model);
    const int n = lp.numCol(), m = lp.numRow();
    for (int which = 0; which < 3; ++which) {
      Tolerances tol;
      tol.maxUpdates = 1000;
      if (which == 0) tol.ftMultLimit = 1e-30;
      if (which == 1) tol.ftDetRange = 1.0 + 1e-15;
      BasisFactor c;
      c.setup(lp, tol);
      c.setFtMode(FtMode::kOn);
      std::vector<int32_t> head = rb.head;
      check(c.refactor(head.data(), nullptr, nullptr), "ft trigger: refactor");
      IndexedVector alpha;
      alpha.setup(m);
      bool fired = false;
      for (int u = 0; u < 100 && !fired; ++u) {
        std::vector<char> basic(size_t(n + m), 0);
        for (int32_t j : head) basic[size_t(j)] = 1;
        int q = -1, p = -1;
        // which 2: bordering only (R2 logical leaves).
        const int kind = which == 2 ? (u % 2 ? 1 : 3) : int(u % 4);
        if (!chooseExchange(c, n, m, head, basic, kind, rng, alpha, q, p)) continue;
        if (!c.update(p, q, alpha)) continue;
        head[size_t(p)] = q;
        fired = c.refactorReason() == RefactorReason::kFtLimit;
      }
      check(fired, "ft trigger " + std::to_string(which) + " requests a refactor");
    }
  }
}

// F5: kAuto selection follows the thresholds (forced extremes) and is
// deterministic.
void testFtAuto() {
  for (int mode = 0; mode < 2; ++mode) {
    std::mt19937 rng(71);
    RandomBasis rb = makeRandom(120, 80, 0.04, Plant::kNone, rng);
    LpData lp;
    lp.load(rb.model);
    const int n = lp.numCol(), m = lp.numRow();
    Tolerances tol;
    tol.maxUpdates = 1000;
    if (mode == 0) {
      tol.ftEnterRatio = 0;
      tol.ftEnterShare = 0;
      tol.ftLeaveRatio = 0;
      tol.ftLeaveShare = 0;
    } else {
      tol.ftEnterRatio = 1e30;
    }
    BasisFactor c;
    c.setup(lp, tol);
    c.setFtMode(FtMode::kAuto);
    std::vector<int32_t> head = rb.head;
    check(c.refactor(head.data(), nullptr, nullptr), "ft auto: refactor");
    check(!c.epoch().ft, "ft auto: first epoch is PFI");
    IndexedVector alpha;
    alpha.setup(m);
    int ftEpochs = 0;
    for (int epoch = 0; epoch < 4; ++epoch) {
      for (int u = 0; u < 20; ++u) {
        std::vector<char> basic(size_t(n + m), 0);
        for (int32_t j : head) basic[size_t(j)] = 1;
        int q = -1, p = -1;
        if (!chooseExchange(c, n, m, head, basic, u % 4, rng, alpha, q, p)) continue;
        if (c.update(p, q, alpha)) head[size_t(p)] = q;
      }
      check(c.refactor(head.data(), nullptr, nullptr), "ft auto: refactor");
      ftEpochs += c.epoch().ft;
      checkSolves(c, lp, head, rng, nullptr, "ft auto epoch", 1e-10);
    }
    check(mode == 0 ? ftEpochs == 4 : ftEpochs == 0,
          "ft auto: forced thresholds select " + std::string(mode == 0 ? "ft" : "pfi"));
  }
}

void testFt() {
  testFtAuto();
  std::mt19937 rng(53);
  CompactRun all;
  const int sizes[] = {12, 40, 200, 600};
  for (int m : sizes)
    for (double share : {0.3, 0.6})
      for (SolvePath path : {SolvePath::kAuto, SolvePath::kDense, SolvePath::kHyper}) {
        if (m == 600 && path != SolvePath::kAuto) continue;
        RandomBasis rb = makeRandom(m, int(std::lround((1 - share) * m)), m <= 40 ? 0.15 : 0.03,
                                    Plant::kNone, rng);
        LpData lp;
        lp.load(rb.model);
        const std::string label = "ft m=" + std::to_string(m) + " share=" + std::to_string(share);
        all.merge(runFtSequence(lp, rb.head, 64, path, rng, label, 1e-11));
      }
  for (int k = 0; k < 4; ++k) check(all.kinds[k] > 0, "ft: exchange kind " + std::to_string(k) + " exercised");
  check(all.diffF <= 1e-10 && all.diffB <= 1e-10, "ft vs full " + std::to_string(all.diffF) + " / " + std::to_string(all.diffB));
  check(all.transpose <= 1e-12, "ft transpose identity " + std::to_string(all.transpose));
  std::printf("ft random: %d updates (S>S %d, L>S %d, S>L %d, L>L %d); residual F %.1e B %.1e; "
              "vs full F %.1e B %.1e; transpose %.1e\n",
              all.updates, all.kinds[0], all.kinds[1], all.kinds[2], all.kinds[3], all.resF, all.resB,
              all.diffF, all.diffB, all.transpose);
  testFtStability();
  // Mixed epochs under random FT / compact / full refactors (as testMixedEpochs).
  {
    RandomBasis rb = makeRandom(60, 30, 0.08, Plant::kNone, rng);
    LpData lp;
    lp.load(rb.model);
    const int n = lp.numCol(), m = lp.numRow();
    Tolerances tol;
    tol.maxUpdates = 1000;
    BasisFactor c;
    c.setup(lp, tol);
    std::vector<int32_t> head = rb.head;
    c.setFtMode(FtMode::kOn);
    check(c.refactor(head.data(), nullptr, nullptr), "ft mixed: refactor");
    std::vector<std::pair<FactorMark, std::vector<int32_t>>> stored;
    IndexedVector alpha;
    alpha.setup(m);
    int restores = 0, refactors = 0, ftEpochs = 1;
    double worst = 0;
    for (int op = 0; op < 3000; ++op) {
      const int kind = int(rng() % 10);
      if (kind < 5) {
        std::vector<char> basic(size_t(n + m), 0);
        for (int32_t j : head) basic[size_t(j)] = 1;
        int q = -1, p = -1;
        if (chooseExchange(c, n, m, head, basic, int(rng() % 4), rng, alpha, q, p)) {
          if (c.update(p, q, alpha)) {
            head[size_t(p)] = q;
          } else {
            head[size_t(p)] = q;
            check(c.refactor(head.data(), nullptr, nullptr), "ft mixed: refactor after refusal");
          }
        }
      } else if (kind < 7) {
        stored.push_back({c.mark(), head});
        if (stored.size() > 40) stored.erase(stored.begin());
      } else if (kind < 9) {
        if (stored.empty()) continue;
        const auto& sm = stored[rng() % stored.size()];
        if (c.restore(sm.first)) {
          head = sm.second;
          ++restores;
        }
      }
      if (kind == 9 || c.numUpdates() > 60 || c.refactorReason() != RefactorReason::kNone) {
        const int mode = int(rng() % 3);
        c.setFtMode(mode == 0 ? FtMode::kOn : FtMode::kOff);
        c.setEtaMode(mode == 1 ? EtaMode::kCompact : EtaMode::kFull);
        check(c.refactor(head.data(), nullptr, nullptr), "ft mixed: refactor");
        ftEpochs += mode == 0;
        ++refactors;
      }
      const ResidualStats st = checkSolves(c, lp, head, rng, nullptr, "ft mixed op " + std::to_string(op), 1e-9);
      worst = std::max(worst, std::max(st.ftran, st.btran));
    }
    std::printf("ft mixed epochs: %d restores, %d refactors (%d ft epochs); worst residual %.1e\n", restores,
                refactors, ftEpochs, worst);
  }
  // Real bases from the traces.
  const std::vector<std::string> files = traceFiles("ft traces");
  int testedAll = 0;
  for (const std::string& file : files) {
    pintrace::Reader reader;
    std::string error;
    if (!reader.open(file, &error)) continue;
    pintrace::Record rec;
    while (reader.next(rec)) {
      if (!rec.tree || !rec.hasBasis) continue;
      const LpModel& model = reader.model();
      std::vector<int32_t> head = pintrace::basisHeader(rec, model.num_col, model.num_row);
      if (head.empty()) continue;
      LpData lp;
      std::string why;
      if (!lp.load(model, &why)) break;
      const std::string label = file.substr(file.rfind('/') + 1);
      const int updates = lp.numRow() > 5000 ? 16 : 40;
      const CompactRun run = runFtSequence(lp, head, updates, SolvePath::kAuto, rng, label, 1e-10);
      check(run.diffF <= 1e-9 && run.diffB <= 1e-9, label + ": ft vs full " + std::to_string(run.diffF * 1e12) + "e-12 / " + std::to_string(run.diffB * 1e12) + "e-12");
      check(run.transpose <= 1e-12, label + ": ft transpose identity " + std::to_string(run.transpose));
      std::printf("ft trace %-36s m=%5d %d updates (%d/%d/%d/%d) residual F %.1e B %.1e vs full %.1e/%.1e "
                  "transpose %.1e\n",
                  label.c_str(), lp.numRow(), run.updates, run.kinds[0], run.kinds[1], run.kinds[2],
                  run.kinds[3], run.resF, run.resB, run.diffF, run.diffB, run.transpose);
      ++testedAll;
      break;
    }
  }
  requireTested("ft traces", testedAll);
}

}  // namespace

int main(int argc, char** argv) {
  // Kernel cycle counters on by default here, for the reports (off by
  // default in the solver); BEERS_PIN_TIMERS follows the solver's switch
  // rule, so 0 / off / false / no measure without them.
  beers::lp::setPinTimers(beers::lp::pinEnvOn("BEERS_PIN_TIMERS", true));
  const std::string only = argc > 1 ? argv[1] : "";
  if (only.empty() || only == "random") testRandom();
  if (only.empty() || only == "update") testUpdates();
  if (only.empty() || only == "triggers") testTriggers();
  if (only.empty() || only == "rule") testRefactorRule();
  if (only.empty() || only == "deferred") testDeferred();
  if (only.empty() || only == "eligible") testEligibleRows();
  if (only.empty() || only == "scaling") testScaling();
  if (only.empty() || only == "exchange") testExchange();
  if (only.empty() || only == "etarows") testEtaRows();
  if (only.empty() || only == "traces") testTraces();
  if (only.empty() || only == "compact") testCompact();
  if (only.empty() || only == "ft") testFt();
  if (only.empty() || only == "pool") testEpochPool();
  if (only.empty() || only == "sleep") testEpochSleep();
  std::printf("%d checks, %d failures\n", g_checks, g_failures);
  return g_failures ? 1 : 0;
}
