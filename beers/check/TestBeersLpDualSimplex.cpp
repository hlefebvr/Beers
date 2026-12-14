// Unit and workload tests of the Beers LP dual simplex (milestone M2).
// Spec: reports/N-sparse-nla-design.md section 8 (M2-a, M2-b) and Addendum C.
//
//  hand      small hand LPs: optimal, infeasible (certified ray), cutoff
//            (verified bound), boxed flips (BFRT), fixed/free columns,
//            ranged rows, degenerate pairs; KKT check in original units.
//            M2-review regressions: near-zero unbounded column (false
//            Infeasible), forced primal-cleanup interruption, Harris group,
//            tolerance edges (1e-8 / 1e-6 at coefficient scales 1, 1e6,
//            1e-6), tight cutoffs with cost shifts.
//  random    random bounded LPs (mixed column/row bound types, badly scaled
//            rows/columns) vs a native reference solve.  Soundness is
//            decided by independent certificates: rigorous Farkas check
//            (long double, rounding bound, tolP relaxation), Lagrangian
//            bound recomputed from the exported duals for Cutoff and
//            limits, KKT at 1e-7 for Optimal; native decides objective
//            agreement.  Warm re-solves after random edits, tight cutoffs,
//            iteration limits 1..5 that must warm-start to the answer,
//            checkpoint/restore with outstanding shifts (whole state,
//            eligible partition, next solve vs cold).  Default 160 trials
//            of one seed; BEERS_TEST_LP_FUZZ=1 runs 2000 trials x seeds 1..6
//            (BEERS_TEST_LP_FUZZ_TRIALS / BEERS_TEST_LP_FUZZ_SEEDS override).
//  cost      cost edits + primal phase 2 (M6a): hand cases (Unbounded,
//            reversal, raw costs on a cold solve) and random cost-edit
//            sequences (mixed with bound edits, iteration limits, methods
//            auto / dual / primal) vs native at 1e-7 with the same
//            certificates; checkpoints across cost edits (lean round trip,
//            restore of a checkpoint with edited costs, full cost diff back).
//            BEERS_TEST_LP_PARTS=costwl: cost-edit sequences on workload LPs with
//            per-iteration costs of primal vs dual iterations.
//  limits    (also run with hand) the objective sense and the limit
//            statuses: a maximize LP against its negated minimize twin
//            (every export bit for bit, duals against native's at the
//            same basis, cutoff, iteration limit, cost edits, infeasible
//            with its ray), Interrupted, the engine's own iteration cap
//            (testIterationCap hook; dual loop and primal phase 2) with a
//            usable basis, and a 0.1 s time limit on a slow-iteration LP.
//  cols      column and coefficient edits: the basis of a solved state
//            carried onto the edited model (appended columns at a bound,
//            deleted basic columns replaced by replacementLogicals'
//            logicals) and solved from with kPrimalIfFeasible, against a
//            cold solve of the edited model and native; random and
//            degenerate LPs, mixed edit rounds.
//  workload  .pinwl replays (from BEERS_TEST_LP_WORKLOAD_DIR; skipped when
//            unset or absent): per epoch cold seed,
//            warm tree records, reinstalls via checkpoint or cold restore;
//            status/objective agreement with the dump's replay outcome.
//            BEERS_TEST_LP_WORKLOADS=name1,name2 selects traces;
//            BEERS_TEST_LP_WORKLOAD_RECORDS=N caps every trace.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <list>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "Highs.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "lp_record_options.h"
#include "lp_replay.h"
#include "lp_workload.h"

using namespace beers::lp;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    if (g_failures <= 60) std::cerr << "FAIL: " << what << '\n';
  }
}

inline uint64_t tsc() {
#if defined(__x86_64__)
  unsigned lo, hi;
  __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
  return (uint64_t(hi) << 32) | lo;
#else
  return 0;
#endif
}

std::string fmt(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%.12g", v);
  return b;
}

// ---- model helpers ---------------------------------------------------------

const double inf = kLpInf;

struct Dense {
  int m = 0, n = 0;
  std::vector<double> a;  // row-major m x n
  double& at(int i, int j) { return a[size_t(i) * size_t(n) + size_t(j)]; }
};

LpModel toModel(Dense& A, const std::vector<double>& c, const std::vector<double>& cl,
                const std::vector<double>& cu, const std::vector<double>& rl,
                const std::vector<double>& ru, double offset = 0) {
  LpModel md;
  md.num_col = A.n;
  md.num_row = A.m;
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

constexpr double kU = 1.1102230246251565e-16;  // 2^-53

// KKT check in original units from the engine's exports (the 1e-7 contract
// of spec C2/C5).  Primal: column values and row activities A x (from x)
// within bounds; dual: c_j - y^T a_j and y_i with the signs their statuses
// demand.  A violation is measured beyond the floating-point resolution of
// the quantity, (nnz + 64) 2^-53 sum |terms|, the same allowance the
// engine's own verification uses.  residual / redcost: consistency of the
// exported row values and reduced costs (relative).
struct Kkt {
  double primal = 0, dual = 0, residual = 0, redcost = 0, objective = 0;
  bool ok(double tol = 1e-7) const {
    return primal <= tol && dual <= tol && residual <= tol && redcost <= tol;
  }
  std::string str() const {
    return "primal=" + fmt(primal) + " dual=" + fmt(dual) + " residual=" + fmt(residual) +
           " redcost=" + fmt(redcost);
  }
};

Kkt kktCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
             const std::vector<double>& rl, const std::vector<double>& ru,
             const DualSimplex& ds) {
  Kkt k;
  std::vector<double> x, s, y, d;
  ds.getColValues(x);
  ds.getRowValues(s);
  ds.getRowDuals(y);
  ds.getColDuals(d);
  LpBasis b;
  ds.getBasis(b);
  const int n = md.num_col, m = md.num_row;
  std::vector<long double> act(static_cast<size_t>(m), 0.0L);
  std::vector<double> actAbs(static_cast<size_t>(m), 0.0);
  std::vector<int> rowNnz(static_cast<size_t>(m), 0);
  long double obj = md.offset;
  auto beyond = [](double viol, double allow) { return std::max(0.0, viol - allow); };
  for (int j = 0; j < n; ++j) {
    obj += static_cast<long double>(md.col_cost[size_t(j)]) * x[size_t(j)];
    long double dj = md.col_cost[size_t(j)];
    double mag = std::fabs(md.col_cost[size_t(j)]);
    const LpIndex b0 = md.a_start[size_t(j)], b1 = md.a_start[size_t(j) + 1];
    for (LpIndex e = b0; e < b1; ++e) {
      const size_t i = size_t(md.a_index[size_t(e)]);
      const double a = md.a_value[size_t(e)];
      act[i] += static_cast<long double>(a) * x[size_t(j)];
      actAbs[i] += std::fabs(a * x[size_t(j)]);
      ++rowNnz[i];
      dj -= static_cast<long double>(a) * y[i];
      mag += std::fabs(a * y[i]);
    }
    const double djd = double(dj);
    const double allow = double(b1 - b0 + 64) * kU * mag;
    // Consistency beyond the floating-point resolution of c_j - a_j^T y
    // (M9: a basic column of an LP with duals ~1e7 showed |c_j - a_j^T y|
    // = 4.3e-7 against an allowance of ~1e-6 after a long warm sequence).
    const double rc = beyond(std::fabs(djd - d[size_t(j)]), allow) / (1 + std::fabs(djd));
    k.redcost = std::max(k.redcost, rc);
    const double l = cl[size_t(j)], u = cu[size_t(j)];
    k.primal = std::max(k.primal, std::max(l - x[size_t(j)], x[size_t(j)] - u));
    const LpBasisStatus st = b.col_status[size_t(j)];
    double viol = 0;
    if (st == LpBasisStatus::kBasic)
      viol = std::fabs(djd);
    else if (l == u) {
    } else if (st == LpBasisStatus::kLower)
      viol = -djd;
    else if (st == LpBasisStatus::kUpper)
      viol = djd;
    else
      viol = std::fabs(djd);
    k.dual = std::max(k.dual, beyond(viol, allow));
  }
  for (int i = 0; i < m; ++i) {
    const double a = double(act[size_t(i)]);
    const double allow = double(rowNnz[size_t(i)] + 64) * kU * actAbs[size_t(i)];
    k.residual = std::max(k.residual, beyond(std::fabs(a - s[size_t(i)]), allow) / (1 + std::fabs(a)));
    k.primal = std::max(k.primal, beyond(std::max(rl[size_t(i)] - a, a - ru[size_t(i)]), allow));
    const LpBasisStatus st = b.row_status[size_t(i)];
    const double yi = y[size_t(i)];
    if (st == LpBasisStatus::kBasic)
      k.dual = std::max(k.dual, std::fabs(yi));
    else if (rl[size_t(i)] == ru[size_t(i)]) {
    } else if (st == LpBasisStatus::kLower)
      k.dual = std::max(k.dual, -yi);
    else if (st == LpBasisStatus::kUpper)
      k.dual = std::max(k.dual, yi);
    else
      k.dual = std::max(k.dual, std::fabs(yi));
  }
  k.objective = double(obj);
  return k;
}

// Rigorous Farkas certificate check in original units, independent of the
// engine's code path: w = exported ray proves min_x w^T A x > max_s w^T s
// over the boxes RELAXED by tolP = 1e-7 (C5, the engine's only Farkas
// rule since 2026-11-10; w_i > 0 pairs with ru).  z = w^T A in
// long double; an entry on an infinite side is tolerated only below
// 2 (nnz_j + 1) 2^-53 sum_i |w_i a_ij| (the agreed rounding bound, no
// relative skip); the rounding of the sums is charged to the margin.
// Exact sign of sum_k a_k b_k, independently of the engine's ExactSign:
// each product split exactly (fma), then error-free vector-sum passes
// (two-sum, ascending magnitude) until the pass's sum is exact or dominates
// its rounding errors.  2: undetermined (range or no convergence).
int exactDotSign(const std::vector<std::pair<double, double>>& prods) {
  std::vector<double> t;
  for (const auto& pr : prods) {
    const double p = pr.first * pr.second;
    if (p == 0 && pr.first != 0 && pr.second != 0) return 2;
    if (p == 0) continue;
    if (!(std::fabs(p) >= 1.2e-271 && std::fabs(p) <= 1e301)) return 2;
    t.push_back(p);
    t.push_back(std::fma(pr.first, pr.second, -p));
  }
  for (int pass = 0; pass < 200; ++pass) {
    std::sort(t.begin(), t.end(), [](double a, double b) { return std::fabs(a) < std::fabs(b); });
    double sum = 0;
    std::vector<double> err;
    for (double x : t) {
      const double ns = sum + x;
      const double bv = ns - sum;
      const double e = (sum - (ns - bv)) + (x - bv);
      sum = ns;
      if (e != 0) err.push_back(e);
    }
    if (err.empty()) return sum > 0 ? 1 : sum < 0 ? -1 : 0;
    // The pass preserved the exact total sum + sum(err); the sum decides
    // its sign once it dominates the errors by a margin far above the
    // rounding of their magnitude sum.
    double errAbs = 0;
    for (double e : err) errAbs += std::fabs(e);
    if (std::fabs(sum) > 2 * errAbs) return sum > 0 ? 1 : -1;
    err.push_back(sum);
    t.swap(err);
  }
  return 2;
}

// Unbounded certificate, checked exactly on the original data: the
// exported point is feasible within 1e-7 (KKT primal part), the exported
// ray r moves every structural towards an infinite bound, every row
// activity (A r)_i towards an infinite row bound, and c^T r < 0.
bool unboundedCheck(const LpModel& md, const DualSimplex& ds, std::string* why) {
  std::vector<double> r;
  if (!ds.primalRay(r) || int(r.size()) != md.num_col) {
    *why = "no primal ray";
    return false;
  }
  const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
  if (k.primal > 1e-7) {
    *why = "point not feasible " + fmt(k.primal);
    return false;
  }
  std::vector<std::pair<double, double>> cost;
  std::vector<std::vector<std::pair<double, double>>> rows(size_t(md.num_row));
  for (int j = 0; j < md.num_col; ++j) {
    const double rj = r[size_t(j)];
    if (rj == 0) continue;
    if ((rj > 0 && md.col_upper[size_t(j)] < inf) || (rj < 0 && md.col_lower[size_t(j)] > -inf)) {
      *why = "column " + std::to_string(j) + " blocked";
      return false;
    }
    cost.push_back({md.col_cost[size_t(j)], rj});
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
      rows[size_t(md.a_index[size_t(e)])].push_back({md.a_value[size_t(e)], rj});
  }
  if (exactDotSign(cost) != -1) {
    *why = "c^T r not negative";
    return false;
  }
  for (int i = 0; i < md.num_row; ++i) {
    const int sg = exactDotSign(rows[size_t(i)]);
    if (sg == 2 || (sg > 0 && md.row_upper[size_t(i)] < inf) || (sg < 0 && md.row_lower[size_t(i)] > -inf)) {
      *why = "row " + std::to_string(i) + " blocked (sign " + std::to_string(sg) + ")";
      return false;
    }
  }
  return true;
}

// relax: every bound loosened by relax (1e-7 = tolP: the certified rule;
// 0: infeasible in exact arithmetic, what an absolute-rule claim's ray
// must still prove).
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const DualSimplex& ds, std::string* why = nullptr, double relax = 1e-7) {
  LpSparseVector ray;
  if (!ds.farkasRay(ray)) {
    if (why) *why = "no ray";
    return false;
  }
  std::vector<double> w(size_t(md.num_row), 0.0);
  for (LpIndex k = 0; k < ray.count; ++k)
    w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
  long double minAx = 0, maxS = 0;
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
    const double b = zd > 0 ? cl[size_t(j)] : cu[size_t(j)];
    if (std::isinf(b)) {
      if (std::fabs(zd) <= tau) continue;
      if (why) *why = "col " + std::to_string(j) + " z=" + fmt(zd) + " on an infinite side (tau " + fmt(tau) + ")";
      return false;
    }
    minAx += static_cast<long double>(zd) * b;
    err += (tau + 2 * kU * std::fabs(zd)) * std::fabs(b);
    absSum += std::fabs(zd);
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double wi = w[size_t(i)];
    if (wi == 0) continue;
    const double b = wi > 0 ? ru[size_t(i)] : rl[size_t(i)];
    if (std::isinf(b)) {
      if (why) *why = "row " + std::to_string(i) + " w=" + fmt(wi) + " on an infinite side";
      return false;
    }
    maxS += static_cast<long double>(wi) * b;
    err += 2 * kU * std::fabs(wi * b);
    absSum += std::fabs(wi);
  }
  const double margin = double(minAx - maxS) - err - relax * absSum;
  if (!(margin > 0)) {
    if (why) *why = "margin " + fmt(margin) + " (minAx-maxS=" + fmt(double(minAx - maxS)) + " relax*sum=" + fmt(relax * absSum) + ")";
    return false;
  }
  return true;
}

// Independent Lagrangian bound from the exported duals (original units):
// y = exported row duals, d~_j = c_j - y^T a_j recomputed in long double,
// L = offset + sum_j min(d~ l, d~ u) + sum_i min(y rl, y ru), with an
// infinite-side d~_j tolerated only below 2 (nnz_j + 2) 2^-53 (|c_j| +
// sum |y_i a_ij|) and the rounding subtracted.  -inf when unbounded.
double lagrangeCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                     const std::vector<double>& rl, const std::vector<double>& ru,
                     const DualSimplex& ds) {
  std::vector<double> y;
  ds.getRowDuals(y);
  long double L = md.offset;
  double err = 0;
  for (int j = 0; j < md.num_col; ++j) {
    long double dj = md.col_cost[size_t(j)];
    double mag = std::fabs(md.col_cost[size_t(j)]);
    const LpIndex b0 = md.a_start[size_t(j)], b1 = md.a_start[size_t(j) + 1];
    for (LpIndex e = b0; e < b1; ++e) {
      const double yi = y[size_t(md.a_index[size_t(e)])];
      dj -= static_cast<long double>(yi) * md.a_value[size_t(e)];
      mag += std::fabs(yi * md.a_value[size_t(e)]);
    }
    const double d = double(dj);
    if (d == 0) continue;
    const double tau = 2.0 * double(b1 - b0 + 2) * kU * mag;
    const double b = d > 0 ? cl[size_t(j)] : cu[size_t(j)];
    if (std::isinf(b)) {
      if (std::fabs(d) <= tau) continue;
      return -inf;
    }
    L += static_cast<long double>(d) * b;
    err += (tau + 2 * kU * std::fabs(d)) * std::fabs(b);
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double yi = y[size_t(i)];
    if (yi == 0) continue;
    const double b = yi > 0 ? rl[size_t(i)] : ru[size_t(i)];
    if (std::isinf(b)) return -inf;
    L += static_cast<long double>(yi) * b;
    err += 2 * kU * std::fabs(yi * b);
  }
  return double(L) - err;
}

// Native reference solve (presolve off, dual simplex, serial).
struct Reference {
  HighsModelStatus status;
  double objective;
};
// builtin: the built-in simplex (bilevel_simplex_solver = highs), not the
// engine behind the solver object.
Reference referenceSolve(const LpModel& md, bool builtin = false) {
  Highs h;
  if (builtin) h.setOptionValue("bilevel_simplex_solver", "highs");
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("solver", "simplex");
  h.setOptionValue("threads", 1);
  HighsLp lp;
  lp.num_col_ = md.num_col;
  lp.num_row_ = md.num_row;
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
  return {h.getModelStatus(), h.getInfo().objective_function_value};
}

// ---- hand LPs ----------------------------------------------------------------

void runHand(const std::string& name, Dense A, std::vector<double> c, std::vector<double> cl,
             std::vector<double> cu, std::vector<double> rl, std::vector<double> ru,
             Status expect, double expectObj, double cutoff = inf) {
  LpModel md = toModel(A, c, cl, cu, rl, ru);
  DualSimplex ds;
  std::string why;
  check(ds.load(md, &why), name + ": load " + why);
  Request req;
  req.cutoff = cutoff;
  LpBasis none;
  const Result r = ds.solveFromBasis(none, req);
  check(r.status == expect, name + ": status " + statusName(r.status) + " (" +
                                declineName(r.reason) + ") expected " + statusName(expect));
  if (expect == Status::kOptimal && r.status == Status::kOptimal) {
    check(std::fabs(r.objective - expectObj) <= 1e-9 * std::max(1.0, std::fabs(expectObj)),
          name + ": objective " + fmt(r.objective) + " expected " + fmt(expectObj));
    const Kkt k = kktCheck(md, cl, cu, rl, ru, ds);
    check(k.ok(1e-9), name + ": kkt " + k.str());
  }
  if (r.status == Status::kInfeasible)
    check(farkasCheck(md, cl, cu, rl, ru, ds), name + ": farkas certificate");
  if (expect != Status::kInfeasible) {
    const Reference ref = referenceSolve(md);
    if (ref.status == HighsModelStatus::kOptimal && r.status == Status::kOptimal)
      check(std::fabs(ref.objective - r.objective) <= 1e-9 * std::max(1.0, std::fabs(ref.objective)),
            name + ": native objective " + fmt(ref.objective));
    if (r.status == Status::kCutoff)
      check(ref.objective > cutoff, name + ": cutoff but native optimum " + fmt(ref.objective));
  }
}

void testHand() {
  {  // min -x1 - x2, x1 + x2 <= 1, boxed
    Dense A{1, 2, {1, 1}};
    runHand("simple", A, {-1, -1}, {0, 0}, {1, 1}, {-inf}, {1}, Status::kOptimal, -1);
    runHand("simple-cutoff", A, {-1, -1}, {0, 0}, {1, 1}, {-inf}, {1}, Status::kCutoff, 0,
            -1.5);
  }
  {  // infeasible: x1 + x2 >= 3 with x <= 1
    Dense A{1, 2, {1, 1}};
    runHand("infeasible", A, {1, 1}, {0, 0}, {1, 1}, {3}, {inf}, Status::kInfeasible, 0);
  }
  {  // infeasible equality system
    Dense A{2, 2, {1, 1, 1, -1}};
    runHand("infeasible-eq", A, {0, 0}, {0, 0}, {1, 1}, {1.5, 1}, {1.5, 1}, Status::kInfeasible,
            0);
  }
  {  // fractional knapsack: many boxed flips
    const int n = 12;
    Dense A{1, n, std::vector<double>(static_cast<size_t>(n))};
    std::vector<double> c(static_cast<size_t>(n)), cl(static_cast<size_t>(n), 0), cu(static_cast<size_t>(n), 1);
    std::vector<std::pair<double, int>> ord;
    for (int j = 0; j < n; ++j) {
      A.at(0, j) = 1 + (j * 7) % 5;
      c[size_t(j)] = -(3 + (j * 11) % 7);
      ord.push_back({c[size_t(j)] / A.at(0, j), j});
    }
    std::sort(ord.begin(), ord.end());
    double cap = 13, obj = 0;
    for (auto& o : ord) {
      const int j = o.second;
      const double take = std::min(1.0, cap / A.at(0, j));
      if (take <= 0) break;
      obj += take * c[size_t(j)];
      cap -= take * A.at(0, j);
    }
    runHand("knapsack-bfrt", A, c, cl, cu, {-inf}, {13}, Status::kOptimal, obj);
  }
  {  // free and fixed columns, equality and ranged rows
    // min x0 + 2 x1 - x2 + 0 x3; x0 free, x3 fixed at 2
    // r0: x0 + x1 + x2 = 4 ; r1: 1 <= x0 - x2 + x3 <= 3 ; r2: x1 + x3 >= 2.5
    Dense A{3, 4, {1, 1, 1, 0, 1, 0, -1, 1, 0, 1, 0, 1}};
    LpModel md = toModel(A, {1, 2, -1, 0}, {-inf, 0, 0, 2}, {inf, 10, 3, 2}, {4, 1, 2.5},
                         {4, 3, inf});
    const Reference ref = referenceSolve(md);
    runHand("free-fixed-ranged", A, {1, 2, -1, 0}, {-inf, 0, 0, 2}, {inf, 10, 3, 2}, {4, 1, 2.5},
            {4, 3, inf}, Status::kOptimal, ref.objective);
  }
  {  // degenerate pairs: complementarity-like structure with many ties
    const int k = 6;
    Dense A{k + 1, 2 * k, std::vector<double>(size_t((k + 1) * 2 * k), 0.0)};
    std::vector<double> c(static_cast<size_t>(2 * k)), cl(static_cast<size_t>(2 * k), 0), cu(static_cast<size_t>(2 * k), 1);
    std::vector<double> rl(static_cast<size_t>(k + 1)), ru(static_cast<size_t>(k + 1));
    for (int p = 0; p < k; ++p) {
      A.at(p, 2 * p) = 1;
      A.at(p, 2 * p + 1) = 1;
      rl[size_t(p)] = 1;
      ru[size_t(p)] = 1;
      c[size_t(2 * p)] = 1;
      c[size_t(2 * p + 1)] = 1;
      A.at(k, 2 * p) = 1;
    }
    rl[size_t(k)] = 2;
    ru[size_t(k)] = 2;
    LpModel md = toModel(A, c, cl, cu, rl, ru);
    const Reference ref = referenceSolve(md);
    runHand("degenerate-pairs", A, c, cl, cu, rl, ru, Status::kOptimal, ref.objective);
  }
  {  // badly scaled rows/columns (scaling and original-unit tolerances)
    Dense A{2, 3, {1e6, 2e6, 0, 0, 3e-5, 1e-5}};
    LpModel md = toModel(A, {1e-3, -2, 5e3}, {0, 0, 0}, {10, 1e3, 4}, {1e6, 1e-5},
                         {inf, 2e-5});
    const Reference ref = referenceSolve(md);
    runHand("badly-scaled", A, {1e-3, -2, 5e3}, {0, 0, 0}, {10, 1e3, 4}, {1e6, 1e-5},
            {inf, 2e-5}, Status::kOptimal, ref.objective);
  }
}

// ---- soundness regressions (M2 review) ----------------------------------------

// M2-review HIGH 1: a genuine small entry on an unbounded column must not be
// dropped from the Farkas check as noise.  Columns x0 in [0,1], x1 in
// [0,inf) (coefficients times colScale), x2 free; rows
//   x0 + x1 - x2 = b,   -(1-eps) x1 + x2 = 0.
// Their sum gives x0 + eps x1 = b: feasible (x1 = (b-1)/eps), so the LP
// must never be claimed Infeasible.
void testNoiseColumn() {
  int runs = 0, infeasibleClaims = 0;
  for (double eps : {5e-10, 1e-12}) {
    for (double colScale : {1.0, 1048576.0}) {
      for (int costCase = 0; costCase < 2; ++costCase) {
        for (int seed = 0; seed < 4; ++seed) {
          LpModel md;
          md.num_col = 3;
          md.num_row = 2;
          md.col_cost = {0, costCase ? 1.0 : 0.0, 0};
          md.col_lower = {0, 0, -inf};
          md.col_upper = {1, inf, inf};
          md.row_lower = {1.0001, 0};
          md.row_upper = {1.0001, 0};
          md.a_start = {0, 1, 3, 5};
          md.a_index = {0, 0, 1, 0, 1};
          md.a_value = {1, colScale, -(1 - eps) * colScale, -1, 1};
          DualSimplex ds;
          std::string why;
          check(ds.load(md, &why), "noise-column load " + why);
          ds.config().tieBreak = seed & 1;
          LpBasis bs;
          if (seed >= 2) {
            bs.valid = true;
            bs.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kLower, LpBasisStatus::kBasic};
            bs.row_status = {LpBasisStatus::kLower, LpBasisStatus::kLower};
          }
          Request req;
          const Result r = ds.solveFromBasis(bs, req);
          ++runs;
          if (r.status == Status::kInfeasible) ++infeasibleClaims;
          check(r.status != Status::kInfeasible,
                "noise-column eps=" + fmt(eps) + " scale=" + fmt(colScale) + " cost=" +
                    std::to_string(costCase) + " seed=" + std::to_string(seed) +
                    ": feasible LP claimed Infeasible");
        }
      }
    }
  }
  std::cout << "noise-column: runs=" << runs << " infeasible_claims=" << infeasibleClaims << '\n';
}

// A pair of unbounded columns whose coefficients cancel up to a relative
// residue of 2e-10 or 1e-11 (decimal data truncated at different digits):
//   a x_1 - b x_2 = 1,   -b x_1 + a x_2 [- s] = -1 - gap,   b = a (1 + rel),
//   x >= 0, s in [0, gap / 2].
// The rows sum to -(b - a) (x_1 + x_2) [- s] = -gap, so the LP is feasible
// in exact arithmetic, with x_1 + x_2 of gap / (a rel) = 3.6e6 to 7e12:
// the residue is data, not rounding.  The ratio test cannot pivot on it
// and the solve may decline, but no rule may call the LP Infeasible: a
// claim that treats such an entry as zero, or boxes its column at some
// magnitude, prunes a feasible node.
void testResiduePairFeasible() {
  int runs = 0, infeasibleClaims = 0;
  for (double gap : {1e-3, 1e-2, 1.0, 100.0}) {
    for (double rel : {2e-10, 1e-11}) {
      for (int start = 0; start < 3; ++start) {
        for (int slack = 0; slack < 2; ++slack) {
          const double a = 1.3969008428125, b = a * (1 + rel);
          LpModel md;
          md.num_col = 2 + slack;
          md.num_row = 2;
          md.col_cost = {0, 0};
          md.col_lower = {0, 0};
          md.col_upper = {inf, inf};
          md.row_lower = {1.0, -1.0 - gap};
          md.row_upper = {1.0, -1.0 - gap};
          md.a_start = {0, 2, 4};
          md.a_index = {0, 1, 0, 1};
          md.a_value = {a, -b, -b, a};
          if (slack) {
            md.col_cost.push_back(0);
            md.col_lower.push_back(0);
            md.col_upper.push_back(0.5 * gap);
            md.a_start.push_back(5);
            md.a_index.push_back(1);
            md.a_value.push_back(-1.0);
          }
          DualSimplex ds;
          std::string why;
          check(ds.load(md, &why), "residue-pair load " + why);
          LpBasis bs;
          if (start > 0) {
            bs.valid = true;
            bs.col_status = {start == 1 ? LpBasisStatus::kBasic : LpBasisStatus::kLower, LpBasisStatus::kLower};
            if (slack) bs.col_status.push_back(LpBasisStatus::kLower);
            bs.row_status = {start == 1 ? LpBasisStatus::kLower : LpBasisStatus::kBasic, LpBasisStatus::kBasic};
          }
          const Result r = ds.solveFromBasis(bs, Request());
          ++runs;
          if (r.status == Status::kInfeasible) ++infeasibleClaims;
          check(r.status != Status::kInfeasible,
                "residue-pair gap=" + fmt(gap) + " rel=" + fmt(rel) + " start=" + std::to_string(start) +
                    " slack=" + std::to_string(slack) + ": feasible LP claimed Infeasible");
        }
      }
    }
  }
  std::cout << "residue-pair: runs=" << runs << " infeasible_claims=" << infeasibleClaims << '\n';
}

// A feasible, badly scaled LP whose feasible points all need a column at
// 1e6 or more (issue #223; zero costs, all rows <=):
//   r0: 2 x0 - 1e13 x1 + x2 <= 0       r3: 3e6 x0 - 3000001 x1 <= 0
//   r1: x2 + 1e7 x3 <= 0               r4: -x0 + x1 - 2 x2 + x3 <= -1
//   r2: -x0 + x1 - 1e7 x3 <= 0         x0, x1, x2 >= 0, x3 free.
// Every feasible basis holds x0 and x1, near-dependent in r2 to r4.  The
// scaling (x1 by 2^-6 for its 1e13, r3 by 2^-26) puts x1's tableau entry
// in r3 at 2.3e-10, below the candidate tolerance, although it is 1.0 in
// the LP's own units, and makes the factor's default absolute pivot
// tolerance declare x1 dependent in every such basis.  The engine
// configured as the solver object's simplex (standalone, recovery chain,
// tolerance claim) must answer Optimal with a point that satisfies every
// row within tolP and the rounding of its terms, never Infeasible (the
// tolerance claim accepted the row's vector: radius 6.4e7 in scaled units
// against 13).
void testScaledNearDependentFeasible() {
  LpModel md;
  md.num_col = 4;
  md.num_row = 5;
  md.col_cost = {0, 0, 0, 0};
  md.col_lower = {0, 0, 0, -inf};
  md.col_upper = {inf, inf, inf, inf};
  md.row_lower = {-inf, -inf, -inf, -inf, -inf};
  md.row_upper = {0, 0, 0, 0, -1};
  md.a_start = {0, 4, 8, 11, 14};
  md.a_index = {0, 2, 3, 4, 0, 2, 3, 4, 0, 1, 4, 1, 2, 4};
  md.a_value = {2, -1, 3e6, -1, -1e13, 1, -3000001, 1, 1, 1, -2, 1e7, -1e7, 1};
  for (int seed = 0; seed < 4; ++seed) {
    const std::string tag = "scaled near-dependent seed=" + std::to_string(seed);
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    ds.config().recoverDeclines = true;
    ds.config().seed = uint64_t(seed);
    std::string why;
    check(ds.load(md, &why), tag + ": load " + why);
    LpBasis none;
    Request req;
    const Result r = ds.solveFromBasis(none, req);
    check(r.status == Status::kOptimal,
          tag + ": status " + statusName(r.status) + " (" + declineName(r.reason) + ")");
    // Answered by the restart through x1's pivot, against the pending
    // tolerance claim: the vertex holds row 3 only up to the rounding of
    // its terms (4.1e-4), so the restart's proof is the point of the solve
    // with tightened rows, feasible at tolP in exact arithmetic.
    const Counters& c = ds.counters();
    check(c.smallPivotStarts == 1 && c.smallPivotAnswered == 1 && c.smallPivotTightened == 1 &&
              c.toleranceClaims == 0 && r.recovery == Recovery::kStandalone,
          tag + ": restarts " + std::to_string(c.smallPivotStarts) + ", answered " +
              std::to_string(c.smallPivotAnswered) + ", tightened " + std::to_string(c.smallPivotTightened));
    if (r.status != Status::kOptimal) continue;
    std::vector<long double> act(size_t(md.num_row), 0.0L), mag(size_t(md.num_row), 0.0L);
    for (int j = 0; j < md.num_col; ++j) {
      const double x = ds.colValue(j);
      check(x >= md.col_lower[size_t(j)] - 1e-7, tag + ": column " + std::to_string(j) + " at " + fmt(x));
      for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
        const long double t = static_cast<long double>(md.a_value[size_t(e)]) * x;
        act[size_t(md.a_index[size_t(e)])] += t;
        mag[size_t(md.a_index[size_t(e)])] += t < 0 ? -t : t;
      }
    }
    for (int i = 0; i < md.num_row; ++i)
      check(act[size_t(i)] - md.row_upper[size_t(i)] <= 1e-7L + 1e-14L * mag[size_t(i)],
            tag + ": row " + std::to_string(i) + " violated by " +
                fmt(double(act[size_t(i)] - md.row_upper[size_t(i)])));
  }
}

// Large costs: the Optimal verification recomputes the reduced costs of
// the basic columns from y and holds them to tolD plus the rounding of that
// sum.  With costs of 1e9 next to dense rows whose entries span seven
// orders of magnitude, the residual of an unrefined y = B^{-T} c_B exceeds
// that on some optimal bases, for every factor of the basis: the
// verification failed, the refactor changed nothing, it failed again and
// the solve ended Unreliable (drift).  At the second failure the duals are
// refined instead (Counters::verifyRefines) and the same verification
// decides.  No solve of the family may decline with drift, some must take
// the refined duals, and every Optimal passes the KKT check in original
// units.
//   blocks x_j in [0, 1], 50 precedence rows x_a - x_b <= 0, 12 dense
//   capacity rows with weights 10^[0, 7], costs +-1e9 * 10^[-7, 0].
void testLargeCostVerification() {
  int solves = 0, optimal = 0, drift = 0, otherDeclines = 0, kktBad = 0;
  int64_t refined = 0;
  for (uint32_t seed = 0; seed < 600; ++seed) {
    std::mt19937 rng(seed);
    auto uni = [&](double a, double b) { return a + (b - a) * (double(rng() >> 5) / 134217728.0); };
    const int n = 40;
    std::vector<std::vector<std::pair<int, double>>> cols{size_t(n)};
    LpModel md;
    md.num_col = n;
    int m = 0;
    for (int k = 0; k < 50; ++k) {
      const int a = int(rng() % uint32_t(n)), b = int(rng() % uint32_t(n));
      if (a == b) continue;
      cols[size_t(a)].push_back({m, 1.0});
      cols[size_t(b)].push_back({m, -1.0});
      md.row_lower.push_back(-inf);
      md.row_upper.push_back(0);
      ++m;
    }
    for (int k = 0; k < 12; ++k) {
      double total = 0;
      for (int j = 0; j < n; ++j) {
        const double w = std::pow(10.0, uni(0, 7));
        cols[size_t(j)].push_back({m, w});
        total += w;
      }
      md.row_lower.push_back(-inf);
      md.row_upper.push_back(uni(0.2, 0.6) * total);
      ++m;
    }
    md.num_row = m;
    md.a_start.push_back(0);
    for (int j = 0; j < n; ++j) {
      const double sgn = uni(0, 1) < 0.2 ? 1.0 : -1.0;
      md.col_cost.push_back(sgn * std::pow(10.0, uni(-7, 0)) * 1e9);
      md.col_lower.push_back(0);
      md.col_upper.push_back(1);
      for (const auto& e : cols[size_t(j)]) {
        md.a_index.push_back(e.first);
        md.a_value.push_back(e.second);
      }
      md.a_start.push_back(LpIndex(md.a_index.size()));
    }
    DualSimplex ds;
    std::string why;
    check(ds.load(md, &why), "large-cost load " + why);
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    ++solves;
    refined += ds.counters().verifyRefines;
    if (r.status == Status::kUnreliable) {
      ++(r.reason == Decline::kDrift ? drift : otherDeclines);
      check(r.reason != Decline::kDrift, "large-cost seed=" + std::to_string(seed) + ": declined with drift");
      continue;
    }
    check(r.status == Status::kOptimal, "large-cost seed=" + std::to_string(seed) + ": status " +
                                            std::to_string(int(r.status)) + " of a feasible bounded LP");
    if (r.status != Status::kOptimal) continue;
    ++optimal;
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    if (!k.ok()) ++kktBad;
    check(k.ok(), "large-cost seed=" + std::to_string(seed) + ": KKT " + k.str());
  }
  check(refined > 0, "large-cost: no solve took the refined duals (the family no longer exercises the rule)");
  std::cout << "large-cost: solves=" << solves << " optimal=" << optimal << " refined=" << refined
            << " drift=" << drift << " other_declines=" << otherDeclines << " kkt_bad=" << kktBad << '\n';
}

// M2-review HIGH 2: primal cleanup after shift removal returns "primal
// infeasibility appeared" (forced by the fault hook) with dual
// infeasibilities left.  The engine must repair them before resuming; it
// may never return Optimal with |d_j| > tolD.
//   min -sum x_k,  x_k <= 10 (one row each),  x_k in [0, 5]
// solved to Optimal (x = 5), then every upper bound released to +inf: the
// release shifts the costs, shift removal leaves d_k = -1 at lower, and the
// primal cleanup needs k pivots.
void testPrimalCleanupFault() {
  for (int k : {1, 2, 3}) {
    for (int after : {-1, 0, 1, 2}) {
      if (after >= k) continue;
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      std::vector<double> c(size_t(k), -1.0), cl(size_t(k), 0.0), cu(size_t(k), 5.0);
      std::vector<double> rl(size_t(k), -inf), ru(size_t(k), 10.0);
      LpModel md = toModel(A, c, cl, cu, rl, ru);
      DualSimplex ds;
      ds.config().dualPhase1 = 0;  // the shift + primal cleanup path under test
      check(ds.load(md), "cleanup-fault load");
      Request req;
      LpBasis none;
      Result r = ds.solveFromBasis(none, req);
      const std::string tag = "cleanup-fault k=" + std::to_string(k) + " after=" + std::to_string(after);
      check(r.status == Status::kOptimal && std::fabs(r.objective + 5.0 * k) < 1e-9,
            tag + ": cold " + statusName(r.status) + " " + fmt(r.objective));
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      ds.faultPrimalCleanupAfter = after;
      r = ds.solve(ed, req);
      const int64_t cleanups = ds.counters().primalCleanups;
      check(cleanups > 0, tag + ": primal cleanup not reached");
      check(r.status == Status::kOptimal || r.status == Status::kUnreliable,
            tag + ": status " + statusName(r.status));
      if (r.status == Status::kOptimal) {
        check(std::fabs(r.objective + 10.0 * k) <= 1e-9 * 10 * k,
              tag + ": objective " + fmt(r.objective) + " expected " + fmt(-10.0 * k));
        const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(kk.ok(1e-7), tag + ": kkt " + kk.str());
      }
    }
  }
}

// M4d item 2: the same releases under dual phase 1 (artificial bounds,
// auxiliary problem): Optimal without any primal cleanup, KKT-clean.
void testPhase1Release() {
  for (int mode : {1, 2}) {
    for (int k : {1, 2, 3}) {
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      std::vector<double> c(size_t(k), -1.0), cl(size_t(k), 0.0), cu(size_t(k), 5.0);
      std::vector<double> rl(size_t(k), -inf), ru(size_t(k), 10.0);
      LpModel md = toModel(A, c, cl, cu, rl, ru);
      DualSimplex ds;
      ds.config().dualPhase1 = mode;
      check(ds.load(md), "phase1-release load");
      Request req;
      LpBasis none;
      Result r = ds.solveFromBasis(none, req);
      const std::string tag = "phase1-release mode=" + std::to_string(mode) + " k=" + std::to_string(k);
      check(r.status == Status::kOptimal && std::fabs(r.objective + 5.0 * k) < 1e-9,
            tag + ": cold " + statusName(r.status) + " " + fmt(r.objective));
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      // A cutoff above the optimum first (Optimal), then one below it
      // (Cutoff, certified with the true bounds).
      Request cq;
      cq.cutoff = -10.0 * k + 1.0;
      r = ds.solve(ed, cq);
      check(r.status == Status::kOptimal && std::fabs(r.objective + 10.0 * k) <= 1e-9 * 10 * k,
            tag + ": released " + statusName(r.status) + " " + fmt(r.objective));
      check(ds.counters().primalCleanups == 0, tag + ": primal cleanup ran");
      check(ds.counters().phase1Runs + ds.counters().artificialSolves > 0, tag + ": phase 1 not used");
      const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
      check(kk.ok(1e-7), tag + ": kkt " + kk.str());
      // Tighten back and release again with a cutoff above the optimum.
      Edits t, rel;
      for (int j = 0; j < k; ++j) {
        t.cols.push_back({j, 0.0, 5.0});
        rel.cols.push_back({j, 0.0, inf});
      }
      ds.solve(t, req);
      cq.cutoff = -10.0 * k - 1.0;
      r = ds.solve(rel, cq);
      check(r.status == Status::kCutoff && r.objective > cq.cutoff &&
                r.objective <= -10.0 * k + 1e-7 * 10 * k,
            tag + ": cutoff " + statusName(r.status) + " " + fmt(r.objective));
    }
  }
}

// A basis repair is followed by cost shifts, not by phase 1.  The start
// basis holds two parallel columns, so its factorization replaces one of
// them by a logical.  When the removed column is the cheaper one, its
// reduced cost is a large wrong sign on a column without an upper bound,
// which the large-LP rule (phase1LargeRows) would hand to the auxiliary
// phase 1; that phase 1 pivots the removed column back into the singular
// basis.  Both cost orders reach the optimum without a phase-1 run, and at
// least one of them shifts a wrong sign of the repair.
//   min c0 x0 + c1 x1; r0: x0 + x1 <= 4; r1: x0 + x1 + x2 <= 5;
//   x >= 0, x2 <= 10, with x0 and x1 basic.
void testBasisRepairShifts() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 1) = 1;
  A.at(1, 2) = 1;
  int64_t repairShifts = 0;
  for (int order = 0; order < 2; ++order) {
    const std::vector<double> c = order == 0 ? std::vector<double>{-1, -2, 0} : std::vector<double>{-2, -1, 0};
    LpModel md = toModel(A, c, {0, 0, 0}, {inf, inf, 10}, {-inf, -inf}, {4, 5});
    DualSimplex ds;
    ds.config().phase1LargeRows = 1;  // every LP takes the large-LP phase-1 rule
    check(ds.load(md), "basis-repair load");
    LpBasis bs;
    bs.valid = true;
    bs.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kBasic, LpBasisStatus::kLower};
    bs.row_status = {LpBasisStatus::kUpper, LpBasisStatus::kUpper};
    Request req;
    const Result r = ds.solveFromBasis(bs, req);
    const std::string tag = "basis-repair order=" + std::to_string(order);
    check(r.status == Status::kOptimal && std::fabs(r.objective + 8.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    check(ds.counters().phase1Runs == 0 && ds.counters().artificialSolves == 0,
          tag + ": phase 1 runs " + std::to_string(ds.counters().phase1Runs) + ", boxed " +
              std::to_string(ds.counters().artificialSolves));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
    repairShifts += ds.counters().repairShifts;
  }
  check(repairShifts > 0, "basis-repair: no wrong sign of the repair was shifted");
}

// The basis repair's shift rule covers the dual repair that follows the
// repair in the same solve only.  A primal cold start from the singular
// basis of testBasisRepairShifts repairs it and reaches the optimum by
// primal pivots, without a dual repair after the factorization.  The next
// warm solve edits the cost of x0 (no upper bound) to a large wrong sign:
// under the large-LP rule (phase1LargeRows) that wrong sign starts phase 1;
// it is not shifted as a wrong sign of the repair.
void testBasisRepairFlagPerSolve() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 1) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {-1, -2, 0}, {0, 0, 0}, {inf, inf, 10}, {-inf, -inf}, {4, 5});
  DualSimplex ds;
  ds.config().phase1LargeRows = 1;
  check(ds.load(md), "repair-per-solve load");
  LpBasis bs;
  bs.valid = true;
  bs.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kBasic, LpBasisStatus::kLower};
  bs.row_status = {LpBasisStatus::kUpper, LpBasisStatus::kUpper};
  Request primal;
  primal.method = Method::kPrimal;
  Result r = ds.solveFromBasis(bs, primal);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 8.0) < 1e-9,
        std::string("repair-per-solve primal start: ") + statusName(r.status) + " " + fmt(r.objective));
  const int64_t shifts0 = ds.counters().repairShifts;
  const int64_t triggers0 = ds.counters().phase1Triggers;
  Edits ed;
  ed.costs.push_back({0, -100.0});
  md.col_cost[0] = -100.0;
  Request dual;
  dual.method = Method::kDual;
  r = ds.solve(ed, dual);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 400.0) < 1e-7,
        std::string("repair-per-solve warm: ") + statusName(r.status) + " " + fmt(r.objective));
  check(ds.counters().repairShifts == shifts0,
        "repair-per-solve: a wrong sign of the next solve was shifted as one of the repair");
  check(ds.counters().phase1Triggers > triggers0, "repair-per-solve: the wrong sign did not start phase 1");
  const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
  check(kk.ok(1e-7), "repair-per-solve: kkt " + kk.str());
}

// Request::perturbColdEntry: a solve that enters from a basis
// (solveFromBasis) takes the entry perturbation only when the request asks
// for it (or Config::perturbColdSolves is set); both reach the optimum.
//   min x2; r0: x0 + x1 = 1; r1: x0 + x2 >= 2; x0, x1, x2 in [0, 10],
// started with x1 and r1 basic: r1 is primal infeasible at entry and x0, x1
// are zero-cost structurals.
void testPerturbColdEntry() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {0, 0, 1}, {0, 0, 0}, {10, 10, 10}, {1, 2}, {1, inf});
  for (int asked = 0; asked < 2; ++asked) {
    DualSimplex ds;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = false;
    check(ds.load(md), "perturb-cold load");
    LpBasis bs;
    bs.valid = true;
    bs.col_status = {LpBasisStatus::kLower, LpBasisStatus::kBasic, LpBasisStatus::kLower};
    bs.row_status = {LpBasisStatus::kLower, LpBasisStatus::kBasic};
    Request req;
    req.perturbColdEntry = asked != 0;
    const Result r = ds.solveFromBasis(bs, req);
    const std::string tag = std::string("perturb-cold ") + (asked ? "asked" : "default");
    check(r.status == Status::kOptimal && std::fabs(r.objective - 1.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    check(ds.counters().entryPerturbations == asked,
          tag + ": entry perturbations " + std::to_string(ds.counters().entryPerturbations));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
  }
}

// perturbCosted: the entry perturbation of a standalone engine on a
// workspace engine, for an LP whose structurals all carry a cost.  The
// workspace perturbation leaves costed columns alone; with the flag they are
// shifted, also above perturbMaxRows (where single-entry columns stay
// exempt).  Both reach the optimum.
//   min x0 + x1 + x2; r0: x0 + x1 = 1; r1: x0 + x2 >= 2; x in [0, 10].
void testPerturbCosted() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {1, 1, 1}, {0, 0, 0}, {10, 10, 10}, {1, 2}, {1, inf});
  for (int variant = 0; variant < 3; ++variant) {
    DualSimplex ds;
    ds.config().entryPerturb = true;
    ds.config().perturbCosted = variant != 0;
    if (variant == 2) ds.config().perturbMaxRows = 1;  // a "large" LP
    check(ds.load(md), "perturb-costed load");
    Request req;
    req.perturbColdEntry = true;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    const std::string tag = "perturb-costed " + std::to_string(variant);
    check(r.status == Status::kOptimal && std::fabs(r.objective - 2.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    const int64_t shifts = ds.counters().entryShifts;
    check(variant == 0 ? shifts == 0 : shifts >= 1, tag + ": entry shifts " + std::to_string(shifts));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
  }
}

// refinePrimal: one refinement step of the basic values does not raise the
// row residual |A x - r| (compensated, original units) of an optimum, keeps
// it optimal, and counts when it moves x_B.  The LP: equality rows of
// magnitude ~1e10 (one column with coefficients ~1e8 per row), the kind of
// row on which an unrefined residual exceeds an absolute 1e-6.
void testRefinePrimal() {
  const int m = 12, n = 30;
  Dense A{m, n, std::vector<double>(size_t(m * n), 0.0)};
  uint64_t h = 0x243F6A8885A308D3ull;
  auto rnd = [&]() {
    h ^= h << 13;
    h ^= h >> 7;
    h ^= h << 17;
    return double(h >> 11) * (1.0 / 9007199254740992.0);
  };
  std::vector<double> xs(n, 0.0);
  for (int j = 0; j < n; ++j) xs[size_t(j)] = 10 * rnd();
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < n; ++j)
      if (j == i || rnd() < 0.3) A.at(i, j) = j == i ? 1e8 * (1 + rnd()) : 1 + 1e4 * rnd();
  std::vector<double> rhs(size_t(m), 0.0);
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < n; ++j) rhs[size_t(i)] += A.at(i, j) * xs[size_t(j)];
  std::vector<double> c(n, 0.0);
  for (int j = 0; j < n; ++j) c[size_t(j)] = 1 + rnd();
  LpModel md = toModel(A, c, std::vector<double>(size_t(n), 0.0), std::vector<double>(size_t(n), 100.0), rhs, rhs);
  auto residual = [&](DualSimplex& ds) {
    std::vector<double> x, r;
    ds.getColValues(x);
    ds.getRowValues(r);
    double worst = 0;
    for (int i = 0; i < m; ++i) {
      long double a = 0;
      for (int j = 0; j < n; ++j) a += static_cast<long double>(A.at(i, j)) * x[size_t(j)];
      worst = std::max(worst, std::fabs(double(a - static_cast<long double>(rhs[size_t(i)]))));
    }
    return worst;
  };
  DualSimplex ds;
  check(ds.load(md), "refine-primal load");
  const Result r = ds.solveFromBasis(LpBasis(), Request());
  check(r.status == Status::kOptimal, "refine-primal: " + std::string(statusName(r.status)));
  const double before = residual(ds);
  const bool moved = ds.refinePrimal();
  const double after = residual(ds);
  check(after <= before, "refine-primal: residual " + fmt(before) + " -> " + fmt(after));
  check(ds.counters().primalRefines == (moved ? 1 : 0), "refine-primal: counted");
  const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
  check(kk.ok(1e-7), "refine-primal: kkt " + kk.str());
  // The state stays a warm start: a re-solve without edits is optimal at
  // once, with the same objective.
  const Result w = ds.solve(Edits(), Request());
  check(w.status == Status::kOptimal && w.iterations == 0 &&
            std::fabs(w.objective - r.objective) <= 1e-9 * std::max(1.0, std::fabs(r.objective)),
        "refine-primal: warm re-solve " + std::string(statusName(w.status)) + " it " + std::to_string(w.iterations));
  std::printf("refine-primal: residual %.3g -> %.3g (moved %d)\n", before, after, int(moved));
}

// Free-column rule (perturbFreeAbort 0, 4, 5): the entry perturbation of the basic zero-cost
// column x1 moves y_0 and turns the nonbasic free column x0 dual
// infeasible; with the knob the perturbation is dropped for the solve (the
// reference solver's found-free -> phase-1-unbounded -> cleanup outcome),
// without it the solve is perturbed and repaired.  Both reach the optimum.
//   min x2; r0: x0 + x1 = 1; r1: x0 + x2 >= 2; x0 free, x1, x2 in [0, 10].
void testPerturbFreeAbort() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {0, 0, 1}, {-inf, 0, 0}, {inf, 10, 10}, {1, 2}, {1, inf});
  for (int mode : {0, 4, 5}) {
    DualSimplex ds;
    ds.config().perturbFreeAbort = mode;
    // mode 5: one free column of three is enough; mode 4 is left to its
    // per-solve gate (default threshold of 100 free columns).
    if (mode != 4) ds.config().perturbFreeMin = 1;
    ds.config().perturbFreeShare = 0.1;
    ds.config().perturbColdSolves = true;  // perturb this (cold) entry
    ds.config().entryPerturb = true;
    // Column 1 (the perturbed basic one) has a single entry, which gets
    // Koberstein's smallest density weight 1e-2 (xi ~ 5e-8..1e-7 <= tolD):
    // scale it so the shift it moves into the free column's d is clearly
    // beyond tolD.
    ds.config().entryPerturbMultiplier = 10;
    check(ds.load(md), "perturb-free load");
    LpBasis bs;
    bs.valid = true;
    bs.col_status = {LpBasisStatus::kZero, LpBasisStatus::kBasic, LpBasisStatus::kLower};
    bs.row_status = {LpBasisStatus::kLower, LpBasisStatus::kBasic};
    Request req;
    const Result r = ds.solveFromBasis(bs, req);
    const std::string tag = "perturb-free mode=" + std::to_string(mode);
    check(r.status == Status::kOptimal && std::fabs(r.objective - 1.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    const Counters& c = ds.counters();
    if (mode == 0)
      check(c.perturbFreeAborts == 0 && c.entryPerturbations == 1,
            tag + ": control not perturbed (aborts " + std::to_string(c.perturbFreeAborts) + ")");
    else if (mode == 5)
      check(c.perturbFreeSkips == 1 && c.perturbFreeAborts == 0 && c.entryPerturbations == 0,
            tag + ": structural rule did not fire (skips " + std::to_string(c.perturbFreeSkips) + ")");
    else
      check(c.perturbFreeAborts == 1 && c.entryPerturbations == 0,
            tag + ": gate did not fire (aborts " + std::to_string(c.perturbFreeAborts) + ", perturbations " +
                std::to_string(c.entryPerturbations) + ")");
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
    std::cout << tag << ": aborts=" << c.perturbFreeAborts << " skips=" << c.perturbFreeSkips
              << " perturbations=" << c.entryPerturbations
              << " iterations=" << r.iterations << '\n';
  }
}

// M2-review MED 5: the Harris group handed to the wrong-sign cleanup must
// contain the members with r_j < t (they turn wrong-signed by the step),
// not the ones with r_j > t.  Three AtLower candidates, all in the Harris
// group; the largest |ahat| (j=1, r=2e-8) enters with t = 2e-8, j=0
// (r=1e-8) turns wrong-signed, j=2 (r=3e-8) keeps its sign.
void testRatioGroup() {
  const int dim = 3;
  IndexedVector row;
  row.setup(dim, 1.0);
  row.set(0, 1.0);
  row.set(1, 2.0);
  row.set(2, 1.5);
  std::vector<uint8_t> status(size_t(dim), kVarLower);
  std::vector<double> d = {1e-8, 4e-8, 4.5e-8};
  std::vector<double> lower(size_t(dim), 0.0), upper(size_t(dim), 1.0);
  std::vector<double> dualTol(size_t(dim), 1e-7);
  RatioTest rt;
  RatioTest::Input in;
  in.alphaRow = &row;
  in.status = status.data();
  in.d = d.data();
  in.lower = lower.data();
  in.upper = upper.data();
  in.dualTol = dualTol.data();
  in.sign = 1;
  in.slope = 1e-3;  // below every group capacity: no bound flip
  in.primalTol = 1e-7;
  in.harrisFactor = 0.5;
  in.tieBreak = false;
  const RatioTest::Result res = rt.run(in);
  check(res == RatioTest::kEntering && rt.entering() == 1,
        "ratio-group: entering " + std::to_string(rt.entering()));
  check(std::fabs(rt.step() - 2e-8) < 1e-20, "ratio-group: step " + fmt(rt.step()));
  const std::vector<int32_t>& g = rt.group();
  const bool has0 = std::find(g.begin(), g.end(), 0) != g.end();
  const bool has2 = std::find(g.begin(), g.end(), 2) != g.end();
  check(has0, "ratio-group: member with r < t (turns wrong-signed) missing");
  check(!has2, "ratio-group: member with r > t (keeps its sign) listed");
  // After the step the listed member is wrong-signed, the other is not.
  check(d[0] - rt.step() * 1.0 < 0 && d[2] - rt.step() * 1.5 > 0, "ratio-group: sign premise");
}

// A free nonbasic column with a noise reduced cost and a pivot entry
// between the candidate and the pivot tolerance (1e-9 < |ahat| < 1e-7)
// pins the Harris bound just below zero: its group holds that column
// alone, which cannot pivot.  Without passSmall the row is rejected; with
// it the column is passed (listed in passed()) and the next group, an
// acceptable pivot, enters.  A row whose candidates are all small stays
// rejected either way.
void testRatioPassSmall() {
  const int dim = 3;
  IndexedVector row;
  row.setup(dim, 1.0);
  row.set(0, -9e-9);
  row.set(1, 1.0);
  row.set(2, 0.5);
  std::vector<uint8_t> status = {kVarFree, kVarLower, kVarLower};
  std::vector<double> d = {5e-23, 0.0, 1e-6};
  const std::vector<double> lower = {-inf, 0.0, 0.0}, upper = {inf, inf, inf};
  const std::vector<double> dualTol(size_t(dim), 1e-7);
  RatioTest rt;
  RatioTest::Input in;
  in.alphaRow = &row;
  in.status = status.data();
  in.d = d.data();
  in.lower = lower.data();
  in.upper = upper.data();
  in.dualTol = dualTol.data();
  in.sign = 1;
  in.slope = 1.0;
  in.primalTol = 1e-7;
  in.harrisFactor = 0.5;
  in.tieBreak = false;
  check(rt.run(in) == RatioTest::kRejected, "ratio-pass-small: rejected without passSmall");
  check(rt.passed().empty(), "ratio-pass-small: passed listed without passSmall");
  in.passSmall = true;
  const RatioTest::Result res = rt.run(in);
  check(res == RatioTest::kEntering && rt.entering() == 1,
        "ratio-pass-small: entering " + std::to_string(rt.entering()));
  check(rt.passed().size() == 1 && rt.passed()[0] == 0, "ratio-pass-small: the free column is not the passed one");
  check(rt.flips().empty(), "ratio-pass-small: a passed candidate was flipped");
  // Only small candidates: no acceptable pivot anywhere.
  IndexedVector small;
  small.setup(dim, 1.0);
  small.set(0, -9e-9);
  small.set(1, 5e-8);
  in.alphaRow = &small;
  check(rt.run(in) == RatioTest::kRejected, "ratio-pass-small: all-small row not rejected");
  check(rt.passed().empty(), "ratio-pass-small: passed listed on a rejected row");
}

// Proposed test 2 (tolerance edges): min x1 + x2, a x1 + a x2 >= 2 a cu +
// delta, x in [0, cu], at coefficient scale a in {1, 1e6, 1e-6}.  The
// infeasibility rule is the native solver's absolute one (since 2026-11-15):
// a claim needs a leaving variable violated by more than tolP = 1e-7 (its
// original units) with no ratio-test candidate, and a ray whose gap exceeds
// tolP as well and is resolved beyond rounding (the rounding bound of the
// gap within 1e-6 of it).  So
//  - delta = -1e-8 (feasible by 1e-8): never Infeasible; Optimal must pass
//    KKT at 1e-7;
//  - delta = 1e-8: the row is violated by 1e-8 < tolP, but a structural
//    basic in it is off by delta / a: never Infeasible at a = 1 and 1e6,
//    allowed at a = 1e-6 (x off by 1e-2);
//  - delta = 1e-6: Infeasible allowed (at a = 1e6 the scaled row is off
//    by about 1e-12 only, below the rounding of its bounds: native calls
//    it feasible, the engine must not claim);
// and every claim is infeasible in exact arithmetic (an exported ray with
// a positive unrelaxed margin) and Infeasible for the native solver too.
void testToleranceEdges() {
  int runs = 0, claimed = 0;
  for (double a : {1.0, 1e6, 1e-6}) {
    for (double delta : {1e-8, 1e-6, -1e-8}) {
      for (double cu : {1.0, 3.0}) {
        Dense A{1, 2, {a, a}};
        const double rl = 2 * a * cu + delta;
        LpModel md = toModel(A, {1, 1}, {0, 0}, {cu, cu}, {rl}, {inf});
        DualSimplex ds;
        check(ds.load(md), "tolerance-edge load");
        Request req;
        LpBasis none;
        const Result r = ds.solveFromBasis(none, req);
        ++runs;
        const std::string tag = std::string("tolerance-edge a=") +
                                fmt(a) + " delta=" + fmt(delta) + " cu=" + fmt(cu);
        if (r.status == Status::kInfeasible) {
          ++claimed;
          check(delta > 0 && (delta > 1e-7 || delta / a > 1e-7), tag + ": Infeasible within tolP");
          check(r.hasRay, tag + ": no ray exported");
          std::string why;
          check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0),
                tag + ": farkas (exact) " + why);
          check(referenceSolve(md).status == HighsModelStatus::kInfeasible, tag + ": native does not prune");
        }
        if (r.status == Status::kOptimal) {
          const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
          check(k.ok(1e-7), tag + ": kkt " + k.str());
        }
        if (delta < 0 || (delta <= 1e-8 && a >= 1) || a > 1)
          check(r.status != Status::kInfeasible, tag + ": claimed Infeasible");
      }
    }
  }
  std::cout << "tolerance-edges: runs=" << runs << " infeasible claims=" << claimed << '\n';
}

// A bound on the tolerance edge (the absolute rule's threshold is the row
// selection's).  x is tied to a column y fixed at a v by the row
// a x - y = 0, so the LP holds x at v, and x carries the bound u = v -+
// tolP: a tree that excludes the value v of a continuous column leaves
// exactly this.  The row selection compares x against fl(u +- tolP), which
// resolves the violation v - u to one unit in the last place of the bound,
// so for each v and side the test walks u over the neighbouring doubles:
//  - beyond: four doubles past the first bound the selection calls
//    violated (a violation of tolP (1 + 1e-9 .. 1e-7)).  The engine must
//    answer by itself, never Unreliable.  On the unit shape (a = 1) the
//    answer is Infeasible by the absolute rule, as the native solver's; on
//    every shape an Infeasible answer exports a ray that proves
//    infeasibility in exact arithmetic;
//  - within: the bound with the largest violation not above tolP (v - u
//    is exact in double).  Never Infeasible: Optimal, passing KKT;
//  - as written: fl(v -+ tolP) falls on either side with the rounding.
//    Where the two forms of the comparison (x against fl(u +- tolP), and
//    the row's activity x - y against tolP when the row's logical is the
//    basic one) disagree in the last place, either answer stands; where
//    they agree it is the expected one.  Always answered by the engine.
// The wide shape (a = 1/8, y fixed at v / 8) scales the column x, so the
// tolerance of x in the engine's scaled units is tolP / 8: a violation of
// tolP in original units is selected there and must be answerable.
void testInfeasibleAtTolerance() {
  const double tolP = 1e-7;  // the engine's default, and the native solver's
  int beyond = 0, within = 0, writtenBeyond = 0, writtenWithin = 0, writtenEither = 0, claims = 0, nativeAgrees = 0;
  for (double a : {1.0, 0.125}) {
    for (double v : {0.5, 1.0, 0.75, 3.0, 0.3, 7.0}) {
      for (int side : {-1, +1}) {
        // side -1: x <= u = v - tolP; side +1: x >= u = v + tolP.
        const auto violation = [&](double u) { return side < 0 ? v - u : u - v; };
        const auto selected = [&](double u) { return side < 0 ? v > u + tolP : v < u - tolP; };
        const auto away = [&](double u) { return std::nextafter(u, side < 0 ? -inf : inf); };
        const auto towards = [&](double u) { return std::nextafter(u, v); };
        const double written = v + side * tolP;
        double uWithin = written;
        while (violation(uWithin) > tolP) uWithin = towards(uWithin);
        while (!(violation(away(uWithin)) > tolP)) uWithin = away(uWithin);
        double uBeyond = uWithin;
        while (!selected(uBeyond)) uBeyond = away(uBeyond);
        for (int k = 0; k < 4; ++k) uBeyond = away(uBeyond);
        check(!selected(uWithin) && violation(uBeyond) < tolP * (1 + 1e-6), "infeasible-at-tolerance: edge bounds");
        enum Kind { kBeyond, kWithin, kWritten };
        struct Edge {
          double u;
          Kind kind;
        };
        for (const Edge& e : {Edge{uBeyond, kBeyond}, Edge{uWithin, kWithin}, Edge{written, kWritten}}) {
          const bool expectInfeasible = selected(e.u) && violation(e.u) > tolP;
          const bool either = selected(e.u) != (violation(e.u) > tolP);
          check(!either || e.kind == kWritten, "infeasible-at-tolerance: edge bound in the last-place band");
          Dense A{1, 2, {a, -1.0}};
          const std::vector<double> cl{side < 0 ? 0.0 : e.u, a * v}, cu{side < 0 ? e.u : 2 * v + 1, a * v};
          LpModel md = toModel(A, {1, 0}, cl, cu, {0}, {0});
          DualSimplex ds;
          check(ds.tolerances().primal == tolP, "infeasible-at-tolerance: default primal tolerance");
          check(ds.load(md), "infeasible-at-tolerance load");
          Request req;
          LpBasis none;
          const Result r = ds.solveFromBasis(none, req);
          char buf[200];
          std::snprintf(buf, sizeof buf, "infeasible-at-tolerance a=%g v=%g side=%d violation/tolP-1=%.3g%s: %s (%s)", a,
                        v, side, violation(e.u) / tolP - 1,
                        e.kind == kWritten ? " [as written]" : e.kind == kBeyond ? " [beyond]" : " [within]",
                        statusName(r.status), declineName(r.reason));
          const std::string tag = buf;
          check(r.status != Status::kUnreliable, tag + ": not answered by the engine");
          if (r.status == Status::kInfeasible) {
            std::string why;
            check(r.hasRay, tag + ": no ray exported");
            check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0),
                  tag + ": farkas (exact) " + why);
            ++claims;
          }
          if (either) {
            if (r.status == Status::kOptimal) {
              const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
              check(k.ok(1e-7 * (1 + 1e-6)), tag + ": kkt " + k.str());
            }
            ++writtenEither;
          } else if (expectInfeasible) {
            if (a == 1.0) {
              check(r.status == Status::kInfeasible, tag + ": not claimed");
              check(ds.counters().absoluteClaims == 1, tag + ": not an absolute claim");
              const bool native = referenceSolve(md).status == HighsModelStatus::kInfeasible;
              check(native, tag + ": native does not prune");
              nativeAgrees += native;
            }
            ++(e.kind == kWritten ? writtenBeyond : beyond);
          } else {
            check(r.status == Status::kOptimal, tag + ": expected Optimal");
            check(ds.counters().absoluteClaims == 0, tag + ": absolute claim within tolP");
            if (r.status == Status::kOptimal) {
              const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
              check(k.ok(1e-7), tag + ": kkt " + k.str());
            }
            ++(e.kind == kWritten ? writtenWithin : within);
          }
        }
      }
    }
  }
  // Both roundings of the written bound occur.
  check(writtenBeyond + writtenEither > 0 && writtenWithin > 0, "infeasible-at-tolerance: one rounding direction only");
  check(beyond == 24 && within == 24 && nativeAgrees == 12, "infeasible-at-tolerance: edge cases not all run");
  std::cout << "infeasible-at-tolerance: beyond=" << beyond << " within=" << within << " written beyond=" << writtenBeyond
            << " written within=" << writtenWithin << " written either=" << writtenEither << " infeasible claims=" << claims
            << " native agrees (unit shape)=" << nativeAgrees << '\n';
}

// Strict Farkas and absolute infeasibility rule contract.  The LPs are
// infeasible in exact arithmetic; with every bound loosened by tolP = 1e-7
// some of them become feasible, so their rays fail the tolP-relaxed
// (certified) Farkas test.
//  - one-row: sum_{j<k} x_j >= k, x_j in [0, 1 - eps]: the vertex with
//    every x_j at its upper bound violates the row by k eps (5e-7 at
//    k = 50, eps = 1e-8: above tolP, so the row is chosen and the ratio
//    test finds no candidate), while the loosened boxes reach
//    k (1 - eps + 1e-7) >= k - 1e-7;
//  - one-column: x >= 1 (row), x in [0, 1 - eps]: eps = 1e-9 is below
//    tolP (never Infeasible), eps = 1e-5 is a control;
//  - scaled (enigma's shape): y - 1e6 x = 0, y in [1, 2], x in [0, 1e-6 -
//    1e-8], max y: y tops out at 1 - 1e-2 (violated by 1e-2, about 1e-5
//    in scaled units: beyond tolP in both), but the ray (1, -1e6) charges
//    1e6 tolP = 0.1 > 1e-2 in the relaxed test.
// Absolute rule (the default, node LPs): every LP whose violation exceeds
// tolP is claimed Infeasible with an exported ray that proves it in exact
// arithmetic (a positive unrelaxed margin), and the native solver agrees;
// the ones within tolP are never claimed.  Certified rule
// (certifiedInfeasible, the cleanup lane): only rays passing the relaxed
// test claim; the others end Unreliable(kUnprovenInfeasible).
// Dumped integer-tree node LPs of lseu-0.900000 (-r mip-lp) that the
// object's own solve answers Infeasible and whose leaving row's ray was void:
//  - seed 0: on a multiplier column at its lower bound 0 with an infinite
//    upper bound, z_j = 2 ybar_41 - 8 ybar_104 = 2.5e-11 (terms of 44.14):
//    BTRAN residue on a column the ratio test passed over, 200 times the
//    rounding bound of the evaluation;
//  - seed 3: z_j = 4.8e-15 on a basic column (two terms of 1), 2.2 times
//    its rounding bound; cancelled through the first row of the column the
//    residue moved onto a free column of that row.
// The engine declined both after rejecting every row.  The ray repair
// (farkasRepairColumn) must give a claim whose exported ray proves the LP
// infeasible in exact arithmetic (margin > 0 with no relaxation), from the
// dumped basis.
void testFarkasRayRepair() {
#ifdef BEERS_CHECK_LP_DUMP_DIR
  for (const char* name : {"integer-tree-lseu-0.900000.blpd", "integer-tree-lseu-0.900000-seed3.blpd"}) {
    LpRequestDumpFile d;
    std::string why;
    const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/" + name;
    check(lpRequestDumpRead(path, d, &why), "ray-repair: read " + path + ": " + why);
    const LpModel& md = d.model;
    DualSimplex ds;
    ds.tolerances().primal = d.defaults.primal_feasibility_tolerance > 0 ? d.defaults.primal_feasibility_tolerance : 1e-7;
    ds.tolerances().dual = d.defaults.dual_feasibility_tolerance > 0 ? d.defaults.dual_feasibility_tolerance : 1e-7;
    ds.config().entryPerturb = false;
    ds.config().recoverDeclines = true;
    check(ds.load(md, &why), "ray-repair load " + why);
    Edits bounds;
    bounds.full = true;
    bounds.colLower = md.col_lower.data();
    bounds.colUpper = md.col_upper.data();
    bounds.rowLower = md.row_lower.data();
    bounds.rowUpper = md.row_upper.data();
    Request req;
    const Result r = ds.solveFromBasis(d.basis, req, WeightMode::kExactIfSmall, &bounds);
    check(r.status == Status::kInfeasible, std::string("ray-repair ") + name + ": " + statusName(r.status));
    check(ds.counters().farkasRepairs > 0, std::string("ray-repair ") + name + ": no ray entry repaired");
    check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0),
          std::string("ray-repair ") + name + ": exported ray does not prove the LP infeasible: " + why);
    std::cout << "ray-repair " << name << ": Infeasible in " << r.iterations << " iterations, "
              << ds.counters().farkasRepairs << " repairs, ray exact\n";
  }
#endif
}

// Infeasible integer-tree node LPs (enigma-0.500000, -r mip-lp, random
// seeds 4 and 7) whose leaving row in the recovery chain's standalone step
// has no ratio-test candidate and a ray that no exact rule accepts: a few
// nonbasic columns with an infinite side carry tableau entries of about
// 1e-13 (genuine, not rounding).  farkasCheck's relative drop zeroes the
// small multipliers of rows with a finite side (equality rows, about 1e-13
// against max |ybar| near 90), which moves z_j off zero on the free basic
// columns of those rows by up to 220 times their rounding bound: the
// tolerance test's unbounded mass mu rises from 1e-13 to 8e-13 (seed 7) and
// from 6e-13 to 6e-12 (seed 4), and the radius condition refuses the
// vector.  The same refined vector with those multipliers kept passes the
// unchanged test, and the claim after the chain answers Infeasible with a
// tolerance proof (on seed 4 with a vector whose remaining mass rows of
// B^{-1} moved off the nonbasic columns, toleranceMix).  The exported ray is checked independently here: every
// point satisfying the rows and the finite bounds has a column on an
// infinite side at magnitude (gap - err) / mu or more, far beyond 1e6.
void testFarkasUndroppedTolerance() {
#ifdef BEERS_CHECK_LP_DUMP_DIR
  auto solve = [](const LpRequestDumpFile& d, const LpModel& md, DualSimplex& ds) {
    const double tolP = d.defaults.primal_feasibility_tolerance, tolD = d.defaults.dual_feasibility_tolerance;
    ds.tolerances().primal = tolP > 0 ? tolP : 1e-7;
    ds.tolerances().dual = tolD > 0 ? tolD : 1e-7;
    ds.config().entryPerturb = false;
    ds.config().recoverDeclines = true;
    std::string why;
    check(ds.load(md, &why), "undropped-tolerance load " + why);
    Edits bounds;
    bounds.full = true;
    bounds.colLower = md.col_lower.data();
    bounds.colUpper = md.col_upper.data();
    bounds.rowLower = md.row_lower.data();
    bounds.rowUpper = md.row_upper.data();
    Request req;
    return ds.solveFromBasis(d.basis, req, WeightMode::kExactIfSmall, &bounds);
  };
  for (const char* name : {"integer-tree-enigma-0.500000-seed4.blpd", "integer-tree-enigma-0.500000-seed7.blpd"}) {
    LpRequestDumpFile d;
    std::string why;
    const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/" + name;
    check(lpRequestDumpRead(path, d, &why), "undropped-tolerance: read " + path + ": " + why);
    const LpModel& md = d.model;
    DualSimplex ds;
    const Result r = solve(d, md, ds);
    const std::string tag = std::string("undropped-tolerance ") + name + ": " + statusName(r.status) + " (" +
                            declineName(r.reason) + ", " + recoveryName(r.recovery) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kTolerance &&
              r.recovery == Recovery::kStandalone,
          tag + ": not claimed by the tolerance claim after the chain");
    check(ds.counters().toleranceUndropped > 0 && ds.counters().toleranceClaims == 1,
          tag + ": the claim does not stand on the undropped vector");
    // No restart through a small scaled pivot (DualSimplex::recover): on
    // seed 4 the standalone step's row has an entering entry above the
    // candidate tolerance (1e-9) but below the pivot acceptance (1e-7) in
    // original units, so it records no restart basis (with 1e-9 as the bar
    // it restarted, ended without a feasible point, and the claim stood).
    check(ds.counters().smallPivotStarts == 0, tag + ": restarted through an entry small in original units");
    // Seed 4 meets a second row (gap 0.153) whose undropped vector still
    // carries 2.1e-11 on two nonbasic columns; rows of B^{-1} move it off
    // them (mass 6e-21) and that candidate, with the larger radius, is the
    // one claimed.
    if (std::string(name).find("seed4") != std::string::npos)
      check(ds.counters().toleranceMixed > 0, tag + ": no candidate after moving the mass");
    check(referenceSolve(md, true).status == HighsModelStatus::kInfeasible,
          tag + ": the built-in simplex does not prune");
    if (r.status != Status::kInfeasible) continue;
    // Independent check of the exported ray w (original units): z = w^T A,
    // long double; infinite-side entries above their rounding bound summed
    // into mu, the rest paired with their bounds.
    LpSparseVector ray;
    check(ds.farkasRay(ray), tag + ": no ray");
    std::vector<double> w(size_t(md.num_row), 0.0);
    for (LpIndex k = 0; k < ray.count; ++k) w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
    long double minAx = 0, maxS = 0;
    double err = 0, mu = 0;
    bool rowInf = false;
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
      const double b = zd > 0 ? md.col_lower[size_t(j)] : md.col_upper[size_t(j)];
      if (std::isinf(b)) {
        mu += std::fabs(zd);
        continue;
      }
      minAx += static_cast<long double>(zd) * b;
      err += (tau + 2 * kU * std::fabs(zd)) * std::fabs(b);
    }
    for (int i = 0; i < md.num_row; ++i) {
      const double wi = w[size_t(i)];
      if (wi == 0) continue;
      const double b = wi > 0 ? md.row_upper[size_t(i)] : md.row_lower[size_t(i)];
      if (std::isinf(b)) rowInf = true;
      maxS += static_cast<long double>(wi) * b;
      err += 2 * kU * std::fabs(wi * b);
    }
    const double gap = double(minAx - maxS) - err;
    const double radius = mu > 0 ? gap / mu : inf;
    std::cout << "  ray: gap " << fmt(gap) << ", unbounded mass " << fmt(mu) << ", radius " << fmt(radius) << '\n';
    check(!rowInf && gap > 0 && radius >= 1e6, tag + ": the exported ray does not bound the LP");
  }
  // Controls: the seed-7 LP with the lower bound 0 of the leaving column
  // (x_108, at -1.39154... on the dumped basis, which is the LP's maximum
  // of x_108) moved down to that maximum and below it.  Both LPs are
  // feasible and must not be claimed infeasible from the same basis.
  for (double lower : {-1.3915424822063549, -1.4}) {
    const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/integer-tree-enigma-0.500000-seed7.blpd";
    LpRequestDumpFile d;
    std::string why;
    check(lpRequestDumpRead(path, d, &why), "undropped-tolerance: read " + path + ": " + why);
    LpModel md = d.model;
    md.col_lower[108] = lower;
    DualSimplex ds;
    const Result r = solve(d, md, ds);
    const Reference ref = referenceSolve(md, true);
    const std::string tag = "undropped-tolerance feasible control x_108 >= " + fmt(lower) + ": " +
                            statusName(r.status) + " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    check(ref.status == HighsModelStatus::kOptimal, tag + ": the built-in simplex does not find the control feasible");
    check(r.status != Status::kInfeasible, tag + ": claimed Infeasible");
    if (r.status == Status::kOptimal)
      check(std::fabs(r.objective - ref.objective) <= 1e-6 * std::max(1.0, std::fabs(ref.objective)),
            tag + ": objective " + fmt(r.objective) + " vs the built-in simplex " + fmt(ref.objective));
  }
#endif
}

// A small LP where moving the unbounded mass is the step that decides.
// Columns y in [0, 1/2], x free, z in [-1, zu], k free, w free; rows
//   y + x - w = 1,   z - x + k = 0,   k = 0,   w - (1 - eps) x = 0,
// so y = 1 - eps x and x = z: infeasible exactly when zu < 1 / (2 eps).
// From the basis {y, z, k, w} the row of y carries eps on the free nonbasic
// x, a cancellation no scaling removes, so the default vector and the same
// vector with its small multipliers kept both leave unbounded mass on x and
// the radius condition refuses them.  Adding the row of z moves that mass
// onto z, which has a finite bound, and the unchanged test accepts.  The
// exported ray is checked independently, and the feasible twins (zu at or
// above 1 / (2 eps), or infinite) are never claimed.
void testFarkasMassMove() {
  const double eps = 8e-10;
  for (double zu : {1.0, 6.3e8, 1e9, inf}) {
    LpModel md;
    md.num_col = 5;
    md.num_row = 4;
    md.col_cost = {0, 0, 0, 0, 0};
    md.col_lower = {0, -inf, -1, -inf, -inf};
    md.col_upper = {0.5, inf, zu, inf, inf};
    md.row_lower = {1, 0, 0, 0};
    md.row_upper = {1, 0, 0, 0};
    md.a_start = {0, 1, 4, 5, 7, 9};
    md.a_index = {0, 0, 1, 3, 1, 1, 2, 0, 3};
    md.a_value = {1, 1, -1, -(1 - eps), 1, 1, 1, -1, 1};
    const double stored = 1.0 - (1.0 - eps);  // the eps the coefficient carries
    const bool feasible = zu >= 0.5 / stored;
    const std::string tag = "mass-move zu=" + fmt(zu);
    DualSimplex ds;
    ds.config().entryPerturb = false;
    ds.config().recoverDeclines = true;
    check(ds.load(md), tag + " load");
    LpBasis b;
    b.valid = true;
    b.exact = true;
    b.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kZero, LpBasisStatus::kBasic, LpBasisStatus::kBasic,
                    LpBasisStatus::kBasic};
    b.row_status = {LpBasisStatus::kLower, LpBasisStatus::kLower, LpBasisStatus::kLower, LpBasisStatus::kLower};
    Request req;
    const Result r = ds.solveFromBasis(b, req);
    if (feasible) {
      check(r.status != Status::kInfeasible, tag + ": feasible, claimed Infeasible");
      continue;
    }
    check(r.status == Status::kInfeasible, tag + ": " + statusName(r.status) + " (" + declineName(r.reason) + ")");
    check(ds.counters().toleranceMixed > 0, tag + ": not answered by a moved vector");
    check(ds.counters().toleranceUndropped == 0, tag + ": answered without moving mass");
    std::string why;
    check(r.status != Status::kInfeasible ||
              farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0),
          tag + ": exported ray refused: " + why);
  }
}


// A dumped warm re-solve of a PADM block LP (mushroom-best_0_100, -r lp-lp:
// 8581 rows, new costs for every column, 5635 primal infeasibilities at
// entry, thousands of large wrong signs on infinite sides).  The shift
// path shifted them away, and their removal left the primal cleanup about
// 2900 dual infeasibilities: two stall declines and the recovery chain,
// 58094 iterations.  More than kPhase1SwitchIters large wrong signs in one
// repair take dual phase 1 at once: Optimal at the solver object's
// objective in at most 1.5 times its 3570 iterations from the same basis,
// without a recovery restart.
void testWarmCostEditPhase1() {
#ifdef BEERS_CHECK_LP_DUMP_DIR
  const char* name = "padm-block-mushroom-best_0_100.blpd";
  LpRequestDumpFile d;
  std::string why;
  const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/" + name;
  check(lpRequestDumpRead(path, d, &why), "cost-edit phase 1: read " + path + ": " + why);
  const LpModel& md = d.model;
  DualSimplex ds;
  ds.tolerances().primal = d.defaults.primal_feasibility_tolerance > 0 ? d.defaults.primal_feasibility_tolerance : 1e-7;
  ds.tolerances().dual = d.defaults.dual_feasibility_tolerance > 0 ? d.defaults.dual_feasibility_tolerance : 1e-7;
  ds.config().entryPerturb = false;
  ds.config().recoverDeclines = true;
  check(ds.load(md, &why), "cost-edit phase 1: load " + why);
  Edits bounds;
  bounds.full = true;
  bounds.colLower = md.col_lower.data();
  bounds.colUpper = md.col_upper.data();
  bounds.rowLower = md.row_lower.data();
  bounds.rowUpper = md.row_upper.data();
  Request req;
  const Result r = ds.solveFromBasis(d.basis, req, WeightMode::kExactIfSmall, &bounds);
  const double ref = -4229.5770031694638;  // the standard dual simplex from the same basis
  check(r.status == Status::kOptimal, std::string("cost-edit phase 1: ") + statusName(r.status));
  check(std::fabs(r.objective - ref) <= 1e-9 * std::fabs(ref), "cost-edit phase 1: objective");
  check(r.recovery == Recovery::kNone, "cost-edit phase 1: answered without a recovery restart");
  check(r.iterations <= 5355, "cost-edit phase 1: " + std::to_string(r.iterations) + " iterations (at most 5355)");
  check(ds.counters().phase1Runs > 0, "cost-edit phase 1: no phase 1");
  std::cout << "cost-edit phase 1 " << name << ": Optimal in " << r.iterations << " iterations\n";
#endif
}

// The proof kind of a Farkas ray that leans on a free column.  Rows
// a_1 f + x_1 >= 1 and -a_2 f + x_2 >= 1, f free, x in [0, 1/4]: the ray
// eliminates f, so z_f = ybar_1 a_1 - ybar_2 a_2 is zero in exact
// arithmetic only when ybar and the coefficients allow it.  With a = (1, 1)
// the products cancel exactly: an exact (or certified) proof.  With
// a = (0.1, 0.3) and the second row's x_2 coefficient 3 (the ray (3, 1)),
// 3 * 0.1 - 0.3 is 2.8e-17 in the stored doubles, within the rounding bound
// of the evaluation: the check ignores it, and the proof built on it is a
// tolerance proof (DualSimplex::farkasCheck).  With a_1 = x_2's coefficient
// = 1 + 2^-52 and a_2 = 1 + 2^-51, z_f is 2^-104: the long double sum
// rounds it to 0, and the exact test still makes the proof a tolerance
// proof.
void testFarkasRoundingSkip() {
  struct Case {
    const char* name;
    double a1, a2, b2;
    bool skip;  // an infinite-side entry within its rounding bound is ignored
  };
  for (const Case& c : {Case{"exact-zero", 1.0, 1.0, 1.0, false}, Case{"rounding-skip", 0.1, 0.3, 3.0, true},
                        Case{"long-double-zero", 1 + 0x1p-52, 1 + 0x1p-51, 1 + 0x1p-52, true}}) {
    Dense A{2, 3, {c.a1, 1.0, 0.0, -c.a2, 0.0, c.b2}};
    const LpModel md = toModel(A, {0, 0, 0}, {-inf, 0, 0}, {inf, 0.25, 0.25}, {1, c.b2}, {inf, inf});
    for (bool certifiedRule : {false, true}) {
      DualSimplex ds;
      ds.config().certifiedInfeasible = certifiedRule;
      check(ds.load(md), "farkas-rounding-skip load");
      Request req;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = std::string("farkas-rounding-skip ") + c.name +
                              (certifiedRule ? " [certified]" : " [absolute]") + ": " + statusName(r.status) +
                              " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
      std::cout << tag << '\n';
      check(r.status == Status::kInfeasible && r.hasRay, tag + ": not claimed");
      check(referenceSolve(md).status == HighsModelStatus::kInfeasible, tag + ": native does not prune");
      if (c.skip)
        check(r.proof == ProofKind::kTolerance, tag + ": expected a tolerance proof");
      else
        check(r.proof == ProofKind::kCertified || r.proof == ProofKind::kExact, tag + ": expected an exact proof");
      if (r.status == Status::kInfeasible)
        check(ds.counters().proofs[0][int(r.proof)] == 1, tag + ": proof not counted");
    }
  }
}

// A Farkas entry whose long double value is 0 on a column with both sides
// finite.  The LP of testFarkasRoundingSkip's long-double-zero case with f
// in [-B, B]: z_f is 2^-104 in exact arithmetic and 0 in long double, so
// its contribution z_f x_f is at most 2^-104 B, uncharged if the entry were
// skipped.  The check charges its rounding bound tau_f (about 1.3e-15)
// times B to the gap's error bound.  With B = 1 the margin (gap 1.5) is
// ample and the proof is certified; with B = 1e16 the charge exceeds the
// gap and the ray is no certified proof.
void testFarkasZeroEntryCharge() {
  const double a1 = 1 + 0x1p-52, a2 = 1 + 0x1p-51, b2 = 1 + 0x1p-52;
  for (double bound : {1.0, 1e16}) {
    const bool ample = bound == 1.0;
    Dense A{2, 3, {a1, 1.0, 0.0, -a2, 0.0, b2}};
    const LpModel md = toModel(A, {0, 0, 0}, {-bound, 0, 0}, {bound, 0.25, 0.25}, {1, b2}, {inf, inf});
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    check(ds.load(md), "farkas-zero-entry-charge load");
    Request req;
    LpBasis none;
    const Result r = ds.solveFromBasis(none, req);
    const std::string tag = std::string("farkas-zero-entry-charge B=") + (ample ? "1" : "1e16") + ": " +
                            statusName(r.status) + " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    if (ample) {
      check(referenceSolve(md).status == HighsModelStatus::kInfeasible, tag + ": native does not prune");
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kCertified,
            tag + ": expected a certified proof");
    } else {
      // The native solver does not decide this badly scaled LP either.
      // Unanswered or a proof of a weaker kind, never a certified one.
      check(r.status == Status::kUnreliable || (r.status == Status::kInfeasible && r.proof != ProofKind::kCertified),
            tag + ": the charge of the zero entry is missing");
    }
  }
}

// Farkas entries within their rounding bound whose evaluated sign may be
// wrong.  Rows a_i1 f + a_i2 g + x_i >= 1 (i = 1..3, x in [0, 1/4]) whose
// (a_i1, a_i2) span the plane positively: every ray eliminates f and g.
// The ray the solver finds has z_f = -2^-65 in long double and an exact
// value > 0 (two inexact long double products cancel), z_g within its
// rounding bound as well.  f in [-10, inf), g in [-10, 10]: z_f is
// charged against the finite lower bound, but its exact sign pairs it
// with the infinite upper one: the proof is claimed (the test that
// decides is unchanged) and labelled a tolerance proof.  f in [-10, 10],
// g in (-inf, 10]: z_g > 0 is charged against its finite upper bound and
// its exact sign agrees: the proof stays certified.  f in [-10, 1e16]:
// z_f's uncertain sign pairs it with either bound, the rounding bound
// times 1e16 exceeds the gap, and no certified proof is claimed (with
// f in [-10, 10] it is).
void testFarkasSignUncertainEntry() {
  const double a11 = 0x1.0a929780db4a3p+0, a12 = 0x1.14a4ae75f901p-6, a21 = -0x1.af8d458e2bfa2p-2,
               a22 = 0x1.f07df6aa7662cp-1, a31 = -0x1.a5faaa4f4f672p-2, a32 = -0x1.c2b6e5426512bp-1;
  struct Case {
    const char* name;
    double fl, fu, gl, gu;
    int expect;  // 0 certified, 1 tolerance, 2 no certified proof
  };
  for (const Case& c : {Case{"flip-to-infinite-side", -10, inf, -10, 10, 1},
                        Case{"sign-agrees", -10, 10, -inf, 10, 0}, Case{"both-finite-small", -10, 10, -10, 10, 0},
                        Case{"both-finite-large", -10, 1e16, -10, 10, 2}}) {
    Dense A{3, 5, {a11, a12, 1.0, 0.0, 0.0, a21, a22, 0.0, 1.0, 0.0, a31, a32, 0.0, 0.0, 1.0}};
    const LpModel md = toModel(A, {0, 0, 0, 0, 0}, {c.fl, c.gl, 0, 0, 0}, {c.fu, c.gu, 0.25, 0.25, 0.25},
                               {1, 1, 1}, {inf, inf, inf});
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    check(ds.load(md), "farkas-sign-uncertain load");
    Request req;
    LpBasis none;
    const Result r = ds.solveFromBasis(none, req);
    const std::string tag = std::string("farkas-sign-uncertain ") + c.name + ": " + statusName(r.status) + " (" +
                            declineName(r.reason) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    // The native solver does not decide the badly scaled case either.
    if (c.expect != 2)
      check(referenceSolve(md).status == HighsModelStatus::kInfeasible, tag + ": native does not prune");
    if (c.expect == 0)
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kCertified,
            tag + ": expected a certified proof");
    else if (c.expect == 1)
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kTolerance,
            tag + ": expected a tolerance proof");
    else
      check(r.status == Status::kUnreliable || (r.status == Status::kInfeasible && r.proof != ProofKind::kCertified),
            tag + ": the charge of the uncertain sign is missing");
  }
}

void testFarkasWithinTolerance() {
  struct Case {
    const char* name;
    LpModel md;
    bool beyondTolP;  // violated by more than tolP (absolute rule claims)
    bool certified;   // a ray passes the tolP-relaxed test
  };
  std::vector<Case> cases;
  struct Row {
    int k;
    double eps;
  };
  for (const Row& c : {Row{50, 1e-8}, Row{50, 1e-5}, Row{1, 1e-9}, Row{1, 1e-5}, Row{10, 5e-8}, Row{10, 1e-6}}) {
    Dense A{1, c.k, std::vector<double>(size_t(c.k), 1.0)};
    const std::vector<double> cost(size_t(c.k), 1.0), cl(size_t(c.k), 0.0), cu(size_t(c.k), 1.0 - c.eps);
    const double viol = c.k * c.eps;
    cases.push_back({"one-row", toModel(A, cost, cl, cu, {double(c.k)}, {inf}), viol > 1e-7,
                     viol > c.k * 1e-7 + 1e-7});
  }
  {
    Dense A{1, 2, {1.0, -1e6}};
    cases.push_back({"scaled", toModel(A, {-1, 0}, {1, 0}, {2, 1e-6 - 1e-8}, {0}, {0}), true, false});
  }
  int unproven = 0, claimed = 0, absolute = 0;
  for (const Case& c : cases) {
    for (bool certifiedRule : {false, true}) {
      DualSimplex ds;
      ds.config().certifiedInfeasible = certifiedRule;
      check(ds.load(c.md), "farkas-within-tol load");
      Request req;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = std::string("farkas-within-tol ") + c.name + " n=" + std::to_string(c.md.num_col) +
                              " ub0=" + fmt(c.md.col_upper[0]) + (certifiedRule ? " [certified]" : " [absolute]") +
                              ": " + statusName(r.status) + " (" + declineName(r.reason) + ")";
      const LpModel& md = c.md;
      if (!c.beyondTolP) {
        check(r.status != Status::kInfeasible, tag + ": claimed Infeasible within tolP");
        if (r.status == Status::kOptimal) {
          const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
          check(k.ok(1e-7), tag + ": kkt " + k.str());
        }
        continue;
      }
      std::string why;
      if (c.certified || !certifiedRule) {
        check(r.status == Status::kInfeasible && r.hasRay, tag + ": not claimed");
        if (r.status == Status::kInfeasible) {
          // The certified rays pass the relaxed test, the others only the
          // exact one.
          check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why,
                            c.certified ? 1e-7 : 0.0),
                tag + ": farkas " + why);
          check(referenceSolve(md).status == HighsModelStatus::kInfeasible, tag + ": native does not prune");
        }
        check(ds.counters().absoluteClaims == (c.certified ? 0 : 1), tag + ": absolute claims counted");
        check(r.proof == (c.certified ? ProofKind::kCertified : ProofKind::kExact),
              tag + ": proof kind " + proofName(r.proof));
        if (!c.certified) ++absolute;
        ++claimed;
        continue;
      }
      // Certified rule, ray failing the relaxed test: the adapter decline.
      check(r.status == Status::kUnreliable && r.reason == Decline::kUnprovenInfeasible,
            tag + ": expected unproven_infeasible");
      check(ds.counters().unprovenRows > 0 && ds.counters().absoluteClaims == 0, tag + ": unproven rows counted");
      ++unproven;
    }
    // The recovery chain with the certified rule (the cleanup lane's
    // engine): without the tolerance claim (the lane's solves at its own
    // tolerance) the solve still declines; with it (the lane's re-solve at
    // the standard tolerance) a ray the certified rule refused is claimed
    // after the chain, as an exact proof of the LP as given; an LP within
    // tolP is never claimed.
    for (bool tolerance : {false, true}) {
      DualSimplex ds;
      ds.config().certifiedInfeasible = true;
      ds.config().recoverDeclines = true;
      ds.config().toleranceClaim = tolerance;
      check(ds.load(c.md), "farkas-within-tol chain load");
      Request req;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = std::string("farkas-within-tol chain ") + c.name + " n=" +
                              std::to_string(c.md.num_col) + " ub0=" + fmt(c.md.col_upper[0]) +
                              (tolerance ? " [tolerance claim]" : " [no tolerance claim]") + ": " +
                              statusName(r.status) + " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
      const LpModel& md = c.md;
      if (!c.beyondTolP) {
        check(r.status != Status::kInfeasible, tag + ": claimed Infeasible within tolP");
        continue;
      }
      if (c.certified) {
        check(r.status == Status::kInfeasible && r.proof == ProofKind::kCertified, tag + ": not certified");
        continue;
      }
      if (!tolerance) {
        check(r.status == Status::kUnreliable && r.reason == Decline::kUnprovenInfeasible,
              tag + ": expected unproven_infeasible");
        check(ds.counters().toleranceClaims == 0, tag + ": tolerance claim counted");
        continue;
      }
      std::string why;
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kExact &&
                r.recovery == Recovery::kStandalone && ds.counters().toleranceClaims == 1,
            tag + ": not claimed after the chain");
      if (r.status == Status::kInfeasible)
        check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0),
              tag + ": farkas " + why);
      check(ds.hasState(), tag + ": no live state after the claim");
    }
  }
  std::cout << "farkas-within-tolerance: claimed=" << claimed << " absolute=" << absolute
            << " unproven(certified rule)=" << unproven << '\n';
}

// Proposed test 3 (tight cutoff with cost shifts).  Part A: min -x0 + c z,
// x0 in [0,5] with row x0 <= 10, z in [0, 1e6] with c = -5e-8 (a wrong-sign
// reduced cost within tolD on a range of 1e6): the incremental objective
// -5 exceeds a cutoff of -5.02 but L(y) = -5.05 does not, so no Cutoff;
// the LP optimum is -5.05.  Part B: the release LP of the cleanup test
// (upper bounds released to +inf force cost shifts), solved warm with the
// cutoff at the optimum -10k +- 1e-9 (1 + 10k): Cutoff only on the minus
// side, and its exported bound must be certified independently.
void testTightCutoff() {
  {
    LpModel md;
    md.num_col = 2;
    md.num_row = 1;
    md.col_cost = {-1, -5e-8};
    md.col_lower = {0, 0};
    md.col_upper = {5, 1e6};
    md.row_lower = {-inf};
    md.row_upper = {10};
    md.a_start = {0, 1, 1};
    md.a_index = {0};
    md.a_value = {1};
    for (double cutoff : {-5.02, -5.05 - 1e-9 * 6.05, -5.05 + 1e-9 * 6.05}) {
      DualSimplex ds;
      check(ds.load(md), "tight-cutoff-A load");
      Request req;
      req.cutoff = cutoff;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = "tight-cutoff-A cutoff=" + fmt(cutoff);
      if (cutoff > -5.05) {
        check(r.status != Status::kCutoff, tag + ": Cutoff above the LP optimum -5.05 (bound " +
                                                  fmt(r.objective) + ")");
        if (r.status == Status::kOptimal)
          check(std::fabs(r.objective + 5.05) <= 1e-9 * 6.05, tag + ": objective " + fmt(r.objective));
      } else if (r.status == Status::kCutoff) {
        const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(L > cutoff && r.objective > cutoff, tag + ": uncertified Cutoff L=" + fmt(L));
      }
    }
  }
  int cutoffClaims = 0;
  for (int k : {1, 2, 3}) {
    const double opt = -10.0 * k;
    for (int side : {-1, 1}) {
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      LpModel md = toModel(A, std::vector<double>(size_t(k), -1.0), std::vector<double>(size_t(k), 0.0),
                           std::vector<double>(size_t(k), 5.0), std::vector<double>(size_t(k), -inf),
                           std::vector<double>(size_t(k), 10.0));
      DualSimplex ds;
      ds.config().dualPhase1 = 0;  // forces the C3 shift path this case tests
      check(ds.load(md), "tight-cutoff-B load");
      Request req;
      LpBasis none;
      ds.solveFromBasis(none, req);
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      Request wreq;
      wreq.cutoff = opt + side * 1e-9 * (1 + std::fabs(opt));
      const Result r = ds.solve(ed, wreq);
      const std::string tag = "tight-cutoff-B k=" + std::to_string(k) + " side=" + std::to_string(side);
      check(ds.counters().costShifts > 0, tag + ": no cost shift was forced");
      if (r.status == Status::kCutoff) {
        ++cutoffClaims;
        check(side < 0, tag + ": Cutoff above the LP optimum (bound " + fmt(r.objective) + ")");
        const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(L > wreq.cutoff && r.objective > wreq.cutoff && r.objective <= opt + 1e-9,
              tag + ": uncertified Cutoff L=" + fmt(L) + " bound " + fmt(r.objective));
      } else if (r.status == Status::kOptimal) {
        check(std::fabs(r.objective - opt) <= 1e-9 * (1 + std::fabs(opt)), tag + ": objective " + fmt(r.objective));
      } else {
        check(r.status == Status::kUnreliable, tag + ": status " + statusName(r.status));
      }
    }
  }
  std::cout << "tight-cutoff: part B cutoff claims=" << cutoffClaims << '\n';
}

// ---- random LPs ----------------------------------------------------------------

struct RandomLp {
  LpModel md;
  Dense A;
};

RandomLp makeRandom(std::mt19937& rng, int m, int n, double density, bool badScale) {
  std::uniform_real_distribution<double> U(0, 1);
  RandomLp R;
  R.A = Dense{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  std::vector<double> rs(static_cast<size_t>(m), 1), cs(static_cast<size_t>(n), 1);
  if (badScale) {
    for (auto& v : rs) v = std::pow(10.0, std::floor(U(rng) * 9) - 4);
    for (auto& v : cs) v = std::pow(10.0, std::floor(U(rng) * 7) - 3);
  }
  for (int i = 0; i < m; ++i) {
    bool any = false;
    for (int j = 0; j < n; ++j)
      if (U(rng) < density) {
        R.A.at(i, j) = std::round((U(rng) * 20 - 10)) * rs[size_t(i)] * cs[size_t(j)];
        any = any || R.A.at(i, j) != 0;
      }
    if (!any) R.A.at(i, int(U(rng) * n)) = rs[size_t(i)];
  }
  std::vector<double> x0(static_cast<size_t>(n)), c(static_cast<size_t>(n)), cl(static_cast<size_t>(n)), cu(static_cast<size_t>(n));
  for (int j = 0; j < n; ++j) {
    const double kind = U(rng);
    const double sc = 1.0 / cs[size_t(j)];
    x0[size_t(j)] = (U(rng) * 4) * sc;
    c[size_t(j)] = std::round(U(rng) * 20 - 10) * cs[size_t(j)];
    if (kind < 0.55) {
      cl[size_t(j)] = 0;
      cu[size_t(j)] = std::ceil(U(rng) * 5) * sc;
      x0[size_t(j)] = std::min(x0[size_t(j)], cu[size_t(j)]);
    } else if (kind < 0.7) {
      cl[size_t(j)] = 0;
      cu[size_t(j)] = inf;
      c[size_t(j)] = std::fabs(c[size_t(j)]) + cs[size_t(j)];
    } else if (kind < 0.8) {
      cl[size_t(j)] = -inf;
      cu[size_t(j)] = 5 * sc;
      x0[size_t(j)] = std::min(x0[size_t(j)], cu[size_t(j)]);
      c[size_t(j)] = -std::fabs(c[size_t(j)]) - cs[size_t(j)];
    } else if (kind < 0.9) {
      cl[size_t(j)] = cu[size_t(j)] = x0[size_t(j)] = std::round(U(rng) * 3) * sc;
    } else {
      cl[size_t(j)] = -inf;
      cu[size_t(j)] = inf;
      c[size_t(j)] = 0;
    }
  }
  std::vector<double> rl(static_cast<size_t>(m)), ru(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) {
    double act = 0;
    for (int j = 0; j < n; ++j) act += R.A.at(i, j) * x0[size_t(j)];
    const double kind = U(rng);
    const double slack = (1 + U(rng) * 3) * rs[size_t(i)];
    if (kind < 0.35) {
      rl[size_t(i)] = -inf;
      ru[size_t(i)] = act + slack;
    } else if (kind < 0.6) {
      rl[size_t(i)] = act - slack;
      ru[size_t(i)] = inf;
    } else if (kind < 0.8) {
      rl[size_t(i)] = ru[size_t(i)] = act;
    } else {
      rl[size_t(i)] = act - slack;
      ru[size_t(i)] = act + slack;
    }
  }
  R.md = toModel(R.A, c, cl, cu, rl, ru, U(rng) * 10);
  return R;
}

// Standalone engines (Config::standalone, no fallback behind a decline)
// on random dual-degenerate LPs (most costs zero) with a stall window of
// one iteration, so the stall rule fires constantly.  Odd trials also
// scale some entries of the free columns to 1e-8 (between the candidate
// and the pivot tolerance), which makes the ratio test meet groups it
// cannot pivot on.  The engine with a fallback declines many of these
// LPs; the standalone one must not decline for a stall or a rejected
// pivot, its Optimal must pass KKT at 1e-7 and its Infeasible the
// tolerance-relaxed Farkas check, it must agree with the default engine
// (no window override) where that one is definitive, and on the
// well-scaled trials with the native solver where that one is definitive
// (on the scaled ones the native solver often ends Unknown or takes another
// point within the tolerances).  A standalone engine with its entry
// perturbation (every structural) and the default window must give the
// same statuses, and the same objectives on the well-scaled trials (on a
// scaled one, both Optimal points can pass KKT at 1e-7 with objectives
// 0.4 % apart: duals of 1e8 on the 1e-8 entries).  The entry-perturbed engines skip the perturbation where
// the slack basis is primal feasible.
void testStandaloneRecovery() {
  std::mt19937 rng(2611);
  std::uniform_real_distribution<double> U(0, 1);
  int lps = 0, declinedA = 0, unreliableB = 0;
  int64_t stalls = 0, passed = 0, rejectRefactors = 0, perturbed = 0;
  for (int trial = 0; trial < 300; ++trial) {
    const int m = 5 + int(U(rng) * 40), n = 5 + int(U(rng) * 60);
    RandomLp R = makeRandom(rng, m, n, 0.15 + U(rng) * 0.35, false);
    LpModel md = R.md;
    const bool scaled = trial % 2 == 1;
    for (int j = 0; j < n; ++j) {
      const bool free = !(md.col_lower[size_t(j)] > -inf) && !(md.col_upper[size_t(j)] < inf);
      if (!free && U(rng) < 0.7) md.col_cost[size_t(j)] = 0;
      // The first entry stays: the column is bounded through its row.
      if (free && scaled)
        for (LpIndex e = md.a_start[size_t(j)] + 1; e < md.a_start[size_t(j) + 1]; ++e)
          if (U(rng) < 0.5) md.a_value[size_t(e)] *= 1e-8;
    }
    DualSimplex a, b, c;
    for (DualSimplex* ds : {&a, &b, &c}) {
      ds->config().certifiedInfeasible = true;
      ds->config().entryPerturb = false;
    }
    a.config().stallWindowMin = 1;
    b.config().stallWindowMin = 1;
    b.config().standalone = true;
    if (!a.load(md) || !b.load(md) || !c.load(md)) continue;
    Request req;
    LpBasis none;
    const Result ra = a.solveFromBasis(none, req);
    const Result rb = b.solveFromBasis(none, req);
    const Result rc = c.solveFromBasis(none, req);
    ++lps;
    declinedA += ra.status == Status::kUnreliable;
    stalls += b.counters().stalls;
    passed += b.counters().shiftsPassed;
    rejectRefactors += b.counters().rejectRefactors;
    const std::string tag = "standalone trial " + std::to_string(trial);
    if (rb.status == Status::kUnreliable) {
      ++unreliableB;
      check(rb.reason != Decline::kStall && rb.reason != Decline::kPivotRejected,
            tag + ": standalone declined " + declineName(rb.reason));
      continue;
    }
    check(rb.status == Status::kOptimal || rb.status == Status::kInfeasible, tag + ": status " + statusName(rb.status));
    if (rb.status == Status::kOptimal) {
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, b);
      check(k.ok(1e-7), tag + ": kkt " + k.str());
    } else if (rb.status == Status::kInfeasible) {
      check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, b), tag + ": farkas certificate");
    }
    if (rc.status == Status::kOptimal || rc.status == Status::kInfeasible) {
      check(rb.status == rc.status, tag + ": " + statusName(rb.status) + " default " + statusName(rc.status));
      if (rb.status == Status::kOptimal && rc.status == Status::kOptimal)
        check(std::fabs(rc.objective - rb.objective) <= 1e-7 * std::max(1.0, std::fabs(rc.objective)),
              tag + ": objective " + fmt(rb.objective) + " default " + fmt(rc.objective));
    }
    // The standalone entry perturbation (every structural) on the same LP
    // and the default stall window: the same answer.
    DualSimplex e;
    e.config().certifiedInfeasible = true;
    e.config().standalone = true;
    if (e.load(md)) {
      const Result re = e.solveFromBasis(none, req);
      perturbed += e.counters().entryPerturbations;
      check(re.status != Status::kUnreliable || (re.reason != Decline::kStall && re.reason != Decline::kPivotRejected),
            tag + ": perturbed standalone declined " + declineName(re.reason));
      if (re.status == Status::kOptimal) {
        const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, e);
        check(k.ok(1e-7), tag + ": perturbed kkt " + k.str());
      }
      if ((re.status == Status::kOptimal || re.status == Status::kInfeasible) &&
          (rb.status == Status::kOptimal || rb.status == Status::kInfeasible)) {
        check(re.status == rb.status, tag + ": perturbed " + statusName(re.status) + " / " + statusName(rb.status));
        if (re.status == Status::kOptimal && rb.status == Status::kOptimal && !scaled)
          check(std::fabs(re.objective - rb.objective) <= 1e-7 * std::max(1.0, std::fabs(rb.objective)),
                tag + ": perturbed objective " + fmt(re.objective) + " / " + fmt(rb.objective));
      }
    }
    if (scaled) continue;
    const Reference ref = referenceSolve(md);
    if (ref.status == HighsModelStatus::kOptimal) {
      check(rb.status == Status::kOptimal, tag + ": native Optimal, standalone " + statusName(rb.status));
      if (rb.status == Status::kOptimal)
        check(std::fabs(ref.objective - rb.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective)),
              tag + ": objective " + fmt(rb.objective) + " native " + fmt(ref.objective));
    } else if (ref.status == HighsModelStatus::kInfeasible) {
      check(rb.status == Status::kInfeasible, tag + ": native Infeasible, standalone " + statusName(rb.status));
    }
  }
  check(declinedA > 0, "standalone: the engine with a fallback never declined");
  check(stalls > 0, "standalone: no stall window fired");
  check(passed > 0, "standalone: no small pivot was passed");
  check(perturbed > 0, "standalone: no entry perturbation ran");
  std::cout << "standalone: lps=" << lps << " declined-with-fallback=" << declinedA << " standalone-unreliable="
            << unreliableB << " stalls=" << stalls << " passed=" << passed << " rejectRefactors=" << rejectRefactors
            << " perturbed=" << perturbed << '\n';
}

// On an LP with at least Config::perturbMaxRows rows the standalone entry
// perturbation leaves the structurals with a single entry unperturbed: such
// a column is a scaled logical of its row, and the logicals are not
// perturbed.  Below that size every structural is perturbed (the vertex
// rule of the small LPs: least mass on the zero-cost columns).
//   min x_m; row i (i < m): s_i + 2 d_0 + d_1 >= 1, row 0 also + x_m;
//   s_i, d_0, d_1, x_m in [0, 10]; every cost zero except x_m's.
// From the slack basis every row is infeasible.  Only d_0 and d_1 are
// perturbed (two shifts; x_m is a costed singleton), so in each leaving
// row the unperturbed singleton s_i (ratio 0) comes before the perturbed
// dense columns and enters on a degenerate pivot that clears its own row
// only: m iterations, objective 0.  With every structural perturbed, the
// random magnitudes decide, and here d_0 enters first and clears every
// row in one iteration.  The test sets the size bound to m for the first
// solve and leaves the default for the second.
void testStandaloneSingletons() {
  const int m = 12;
  Dense A{m, m + 3, std::vector<double>(size_t(m) * size_t(m + 3), 0.0)};
  std::vector<double> c(size_t(m + 3), 0.0), cl(size_t(m + 3), 0.0), cu(size_t(m + 3), 10.0);
  for (int i = 0; i < m; ++i) {
    A.at(i, i) = 1;
    A.at(i, m) = 2;
    A.at(i, m + 1) = 1;
  }
  A.at(0, m + 2) = 1;
  c[size_t(m + 2)] = 1;
  LpModel md = toModel(A, c, cl, cu, std::vector<double>(size_t(m), 1.0), std::vector<double>(size_t(m), inf));
  LpBasis none;
  Request req;
  {
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    ds.config().perturbMaxRows = m;
    check(ds.load(md), "standalone singletons load");
    const Result r = ds.solveFromBasis(none, req);
    check(r.status == Status::kOptimal && std::fabs(r.objective) < 1e-9,
          "standalone singletons: " + std::string(statusName(r.status)) + " " + fmt(r.objective));
    check(ds.counters().entryPerturbations == 1 && ds.counters().entryShifts == 2,
          "standalone singletons: perturbed columns " + std::to_string(ds.counters().entryShifts));
    check(r.iterations == m, "standalone singletons: iterations " + std::to_string(r.iterations));
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(k.ok(1e-7), "standalone singletons: kkt " + k.str());
  }
  {
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    check(ds.load(md), "standalone singletons, small LP: load");
    const Result r = ds.solveFromBasis(none, req);
    check(r.status == Status::kOptimal && std::fabs(r.objective) < 1e-9,
          "standalone singletons, small LP: " + std::string(statusName(r.status)) + " " + fmt(r.objective));
    check(ds.counters().entryPerturbations == 1 && ds.counters().entryShifts == m + 3,
          "standalone singletons, small LP: perturbed columns " + std::to_string(ds.counters().entryShifts));
    check(r.iterations < m, "standalone singletons, small LP: iterations " + std::to_string(r.iterations));
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(k.ok(1e-7), "standalone singletons, small LP: kkt " + k.str());
  }
}

// A cold solve from the slack basis whose costs are dual infeasible beyond
// the shift limit (a free column with cost 1, as the continuous PADM blocks
// have): dual phase 1 runs, and the entry perturbation waits for its end.
// Shifting the wrong signs away instead (the adaptive choice's default on a
// fresh engine), or letting the perturbation's repair shift them, runs
// phase 2 on other costs and leaves the whole LP to the primal cleanup.
//   min x0 + sum_i (1 + 0.1 i) z_i
//   r_i: x0 - y_i + z_i + z_{i-1} = 1 + i, x0 free, y, z >= 0.
// The singleton crash of a dual start from the slack basis on an LP without
// costs, in the shape of a heuristic's dual selection LP: k free columns y
// in every row and one single-entry column s_i >= 0 per row, a_i y + s_i =
// b_i, b = A y* + t (t >= 0, so y* gives a feasible point).  At the slack
// basis every row with b_i != 0 is infeasible; the crash makes s_i basic in
// every row with b_i > 0 (s_i = b_i), the dual simplex is left the rows
// with b_i < 0.  From the slack basis it would pivot every infeasible row
// (each s_i enters at a zero step).  With a cost the LP keeps the slack
// start.
void testSingletonCrash() {
  const int m = 400, k = 12, n = k + m;
  std::mt19937 rng(20261124);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  Dense A{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  std::vector<double> c(size_t(n), 0.0), cl(size_t(n), 0.0), cu(size_t(n), inf), b(size_t(m), 0.0);
  std::vector<double> ys(static_cast<size_t>(k), 0.0);
  for (int j = 0; j < k; ++j) {
    cl[size_t(j)] = -inf;
    ys[size_t(j)] = u(rng);
  }
  int positive = 0, infeasible = 0;
  for (int i = 0; i < m; ++i) {
    double v = 0;
    for (int j = 0; j < k; ++j) {
      A.at(i, j) = u(rng);
      v += A.at(i, j) * ys[size_t(j)];
    }
    A.at(i, k + i) = 1;
    b[size_t(i)] = v + 0.25 * (1 + u(rng));
    positive += b[size_t(i)] > 0;
    infeasible += b[size_t(i)] != 0;
  }
  const LpModel md = toModel(A, c, cl, cu, b, b);
  for (int standalone = 0; standalone < 2; ++standalone) {
    const std::string tag = std::string("singleton crash ") + (standalone ? "standalone" : "workspace");
    DualSimplex ds;
    ds.config().standalone = standalone != 0;
    ds.config().certifiedInfeasible = standalone != 0;
    ds.config().entryPerturb = standalone != 0;
    ds.config().perturbColdSolves = standalone != 0;
    check(ds.load(md), tag + ": load");
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kOptimal, tag + ": " + statusName(r.status));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
    check(ds.counters().crashSwaps == positive,
          tag + ": swaps " + std::to_string(ds.counters().crashSwaps) + " of " + std::to_string(positive));
    check(r.iterations <= infeasible - positive + k,
          tag + ": " + std::to_string(r.iterations) + " iterations for " + std::to_string(infeasible - positive) +
              " rows left infeasible");
    std::cout << tag << ": " << ds.counters().crashSwaps << " swaps, Optimal in " << r.iterations << " iterations ("
              << infeasible << " rows infeasible at slack)\n";
  }
  {
    // A cost on one column: the slack start, no crash.
    std::vector<double> c1 = c;
    c1[0] = 1e-3;
    const LpModel mc = toModel(A, c1, cl, cu, b, b);
    DualSimplex ds;
    check(ds.load(mc), "singleton crash costed: load");
    ds.solveFromBasis(LpBasis(), Request());
    check(ds.counters().crashSwaps == 0, "singleton crash costed: no crash");
  }
}

void testColdSlackPhase1() {
  const int m = 30;
  const int n = 1 + 2 * m;
  Dense A{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  std::vector<double> c(size_t(n), 0.0), cl(size_t(n), 0.0), cu(size_t(n), inf), rhs(size_t(m), 0.0);
  c[0] = 1;
  cl[0] = -inf;
  for (int i = 0; i < m; ++i) {
    A.at(i, 0) = 1;
    A.at(i, 1 + i) = -1;
    A.at(i, 1 + m + i) = 1;
    A.at(i, 1 + m + (i + m - 1) % m) = 1;
    c[size_t(1 + m + i)] = 1 + 0.1 * i;
    rhs[size_t(i)] = 1 + i;
  }
  LpModel md = toModel(A, c, cl, cu, rhs, rhs);
  for (int standalone = 0; standalone < 2; ++standalone) {
    const std::string tag = std::string("cold slack phase 1 ") + (standalone ? "standalone" : "workspace");
    DualSimplex ds;
    ds.config().standalone = standalone != 0;
    ds.config().certifiedInfeasible = standalone != 0;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    check(ds.load(md), tag + ": load");
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kOptimal, tag + ": " + statusName(r.status));
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(k.ok(1e-7), tag + ": kkt " + k.str());
    const Counters& cs = ds.counters();
    check(cs.phase1Runs + cs.artificialSolves >= 1,
          tag + ": phase 1 runs " + std::to_string(cs.phase1Runs) + ", boxed " + std::to_string(cs.artificialSolves));
    check(cs.shiftsInstall == 0, tag + ": install shifts " + std::to_string(cs.shiftsInstall));
    check(cs.entryPerturbations == 1, tag + ": entry perturbations " + std::to_string(cs.entryPerturbations));
    check(cs.perturbRepairShifts == 0 && cs.primalIterations == 0,
          tag + ": perturbation repairs " + std::to_string(cs.perturbRepairShifts) + ", primal cleanup " +
              std::to_string(cs.primalIterations));
    // From the optimal basis: no iteration.
    LpBasis bs;
    ds.getBasis(bs);
    DualSimplex dw;
    dw.config() = ds.config();
    check(dw.load(md), tag + ": reload");
    const Result rw = dw.solveFromBasis(bs, Request());
    check(rw.status == Status::kOptimal && std::fabs(rw.objective - r.objective) <= 1e-9 * (1 + std::fabs(r.objective)),
          tag + ": from the optimal basis " + statusName(rw.status) + " " + fmt(rw.objective) + " vs " + fmt(r.objective));
    check(rw.iterations == 0, tag + ": from the optimal basis, iterations " + std::to_string(rw.iterations));
  }
}

// The full state a checkpoint restores (lean checkpoints are expanded).
DualState expanded(const DualSimplex& ds, const Checkpoint& cp) {
  DualState out;
  ds.expandCheckpoint(cp, out);
  return out;
}

bool statesEqual(const DualState& a, const DualState& b) {
  if (a.head != b.head || a.pos != b.pos || a.status != b.status) return false;
  const size_t nm = size_t(a.n + a.m);
  auto eq = [](const DoubleArray& u, const DoubleArray& v, size_t len) {
    return u.size() >= len && v.size() >= len &&
           std::memcmp(u.data(), v.data(), len * sizeof(double)) == 0;
  };
  return eq(a.x, b.x, nm) && eq(a.d, b.d, nm) && eq(a.lower, b.lower, nm) &&
         eq(a.upper, b.upper, nm) && eq(a.cost, b.cost, nm) && eq(a.w, b.w, size_t(a.m)) &&
         eq(a.infeasVal, b.infeasVal, size_t(a.m)) && a.infeasList == b.infeasList &&
         a.inList == b.inList && a.wrongSign == b.wrongSign && a.objective == b.objective &&
         a.shifted == b.shifted && a.valid == b.valid;
}

// Outcome classes of one checked solve.
struct RandomStats {
  int solves = 0, optimal = 0, infeasible = 0, cutoffs = 0, unreliable = 0, restores = 0;
  int toleranceLevel = 0;       // Optimal, KKT-clean at 1e-7, objective off native (see below)
  int nativeContradicted = 0;   // our certified claim stands against native
  int limits = 0, limitBounds = 0;
  int shiftCutoffRestores = 0;  // checkpoint/restore tests at Cutoff with shifts
  int tightCutoffs = 0;
  int unbounded = 0;            // Unbounded claims (primal phase 2), native agrees
};

// Checks one result against the independent certificates and the native
// reference.  The certificates decide soundness: Infeasible needs a
// rigorous Farkas proof, Cutoff an independent L(y) > cutoff from the
// exported duals, Optimal KKT at 1e-7.  Native is the tie-breaker for
// Optimal objectives: agreement within 1e-7 relative, or "tolerance level"
// (KKT-clean, and below native or within 1e-6 relative above it; a lower
// objective is the safe direction for a bound).
void checkResult(const std::string& tag, const LpModel& md, const DualSimplex& ds, const Result& r,
                 const Reference& ref, double cutoff, RandomStats& st) {
  const std::vector<double>&cl = md.col_lower, &cu = md.col_upper, &rl = md.row_lower,
                     &ru = md.row_upper;
  const bool refOpt = ref.status == HighsModelStatus::kOptimal;
  const bool refInf = ref.status == HighsModelStatus::kInfeasible;
  const double refTol = 1e-7 * std::max(1.0, std::fabs(ref.objective));
  ++st.solves;
  switch (r.status) {
    case Status::kInfeasible: {
      ++st.infeasible;
      std::string why;
      check(farkasCheck(md, cl, cu, rl, ru, ds, &why), tag + " farkas certificate: " + why);
      if (refOpt) ++st.nativeContradicted;
      break;
    }
    case Status::kCutoff: {
      ++st.cutoffs;
      const double L = lagrangeCheck(md, cl, cu, rl, ru, ds);
      check(r.objectiveIsBound && r.objective == r.dualBound && r.objective > cutoff,
            tag + " cutoff export " + fmt(r.objective) + " cutoff " + fmt(cutoff));
      check(L > cutoff, tag + " cutoff not certified: independent L(y)=" + fmt(L) + " cutoff " +
                            fmt(cutoff) + " engine " + fmt(r.objective));
      if (refOpt && r.objective > ref.objective + refTol) {
        check(false, tag + " cutoff bound " + fmt(r.objective) + " above native optimum " + fmt(ref.objective));
        if (const char* path = std::getenv("BEERS_TEST_LP_DUMP_FAIL")) {
          FILE* f = std::fopen(path, "w");
          if (f) {
            std::fprintf(f, "n %d m %d offset %.17g cutoff %.17g L %.17g\n", md.num_col, md.num_row, md.offset, cutoff, L);
            for (int j = 0; j < md.num_col; ++j) {
              std::fprintf(f, "col %d %.17g %.17g %.17g", j, md.col_cost[size_t(j)], cl[size_t(j)], cu[size_t(j)]);
              for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
                std::fprintf(f, " %d:%.17g", int(md.a_index[size_t(e)]), md.a_value[size_t(e)]);
              std::fprintf(f, "\n");
            }
            for (int i = 0; i < md.num_row; ++i) std::fprintf(f, "row %d %.17g %.17g\n", i, rl[size_t(i)], ru[size_t(i)]);
            std::vector<double> y;
            ds.getRowDuals(y);
            for (int i = 0; i < md.num_row; ++i) std::fprintf(f, "y %d %.17g\n", i, y[size_t(i)]);
            std::fclose(f);
          }
        }
      }
      if (refOpt && !(ref.objective > cutoff - 1e-9)) ++st.nativeContradicted;
      break;
    }
    case Status::kOptimal: {
      ++st.optimal;
      const Kkt k = kktCheck(md, cl, cu, rl, ru, ds);
      check(k.ok(1e-7), tag + " kkt " + k.str());
      check(std::fabs(k.objective - r.objective) <= 1e-9 * (1 + std::fabs(r.objective)),
            tag + " objective " + fmt(r.objective) + " vs c^T x " + fmt(k.objective));
      check(ref.status != HighsModelStatus::kUnbounded, tag + " optimal " + fmt(r.objective) + " on an LP native calls unbounded");
      if (refInf) {
        ++st.nativeContradicted;  // KKT-clean point: native's claim is the tolerance artefact
      } else if (refOpt && std::fabs(r.objective - ref.objective) > refTol) {
        const bool tolLevel =
            k.ok(1e-7) && (r.objective < ref.objective ||
                           r.objective - ref.objective <= 1e-6 * std::max(1.0, std::fabs(ref.objective)));
        if (tolLevel)
          ++st.toleranceLevel;
        else {
          check(false, tag + " optimal " + fmt(r.objective) + " native " + fmt(ref.objective));
          if (const char* path = std::getenv("BEERS_TEST_LP_DUMP_FAIL")) {
            FILE* f = std::fopen(path, "w");
            if (f) {
              std::vector<double> x, srow, y, d;
              ds.getColValues(x);
              ds.getRowValues(srow);
              ds.getRowDuals(y);
              ds.getColDuals(d);
              LpBasis b;
              ds.getBasis(b);
              std::fprintf(f, "n %d m %d offset %.17g ours %.17g native %.17g\n", md.num_col, md.num_row, md.offset,
                           r.objective, ref.objective);
              for (int j = 0; j < md.num_col; ++j) {
                std::fprintf(f, "col %d %.17g %.17g %.17g x %.17g d %.17g st %d :", j, md.col_cost[size_t(j)], cl[size_t(j)],
                             cu[size_t(j)], x[size_t(j)], d[size_t(j)], int(b.col_status[size_t(j)]));
                for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
                  std::fprintf(f, " %d:%.17g", int(md.a_index[size_t(e)]), md.a_value[size_t(e)]);
                std::fprintf(f, "\n");
              }
              for (int i = 0; i < md.num_row; ++i)
                std::fprintf(f, "row %d %.17g %.17g s %.17g y %.17g st %d\n", i, rl[size_t(i)], ru[size_t(i)], srow[size_t(i)],
                             y[size_t(i)], int(b.row_status[size_t(i)]));
              std::fclose(f);
            }
          }
        }
      }
      break;
    }
    case Status::kUnbounded: {
      ++st.unbounded;
      // The claim is certified exactly (unboundedCheck); native's
      // Optimal / Unknown on such an LP is its dual-tolerance artefact (e.g.
      // a ray improving by 4e-8 per unit of its largest component), counted
      // as nativeContradicted.
      std::string why;
      const bool certified = unboundedCheck(md, ds, &why);
      check(certified, tag + " unbounded certificate: " + why + ", native status " +
                                              std::to_string(int(ref.status)) + " " + fmt(ref.objective));
      if (ref.status != HighsModelStatus::kUnbounded && ref.status != HighsModelStatus::kUnboundedOrInfeasible)
        ++st.nativeContradicted;
      check(!r.objectiveIsBound && r.objective == -inf, tag + " unbounded export " + fmt(r.objective));
      break;
    }
    case Status::kUnreliable:
      ++st.unreliable;
      break;
    default:
      check(false, tag + " unexpected status " + statusName(r.status));
  }
}

// Random bound edits of one warm round (branch-like pins, tightenings,
// releases, occasional row edit); applied to md and returned as edits.
Edits randomEdits(std::mt19937& rng, LpModel& md, const DualSimplex& ds,
                     const std::vector<double>& cl0, const std::vector<double>& cu0) {
  std::uniform_real_distribution<double> U(0, 1);
  const int n = md.num_col, m = md.num_row;
  Edits ed;
  const int ne = 1 + int(U(rng) * 4);
  std::vector<double> x;
  ds.getColValues(x);
  for (int e = 0; e < ne; ++e) {
    const int j = int(U(rng) * n);
    double lo = md.col_lower[size_t(j)], up = md.col_upper[size_t(j)];
    const double kind = U(rng);
    const double xv = x[size_t(j)];
    if (kind < 0.35) {  // pin to a value (branch-like)
      lo = up = std::isfinite(lo) ? (U(rng) < 0.5 ? lo : (std::isfinite(up) ? up : lo)) : xv;
    } else if (kind < 0.6) {  // tighten upper below the current value
      if (std::isfinite(lo)) up = std::max(lo, std::floor(xv * 0.5));
    } else if (kind < 0.8) {  // tighten lower
      if (std::isfinite(up)) lo = std::min(up, std::ceil(xv + 0.5));
    } else {  // release to the original bounds
      lo = cl0[size_t(j)];
      up = cu0[size_t(j)];
    }
    md.col_lower[size_t(j)] = lo;
    md.col_upper[size_t(j)] = up;
    ed.cols.push_back({j, lo, up});
  }
  if (U(rng) < 0.3) {  // row edit
    const int i = int(U(rng) * m);
    std::vector<double> s;
    ds.getRowValues(s);
    double lo = md.row_lower[size_t(i)], up = md.row_upper[size_t(i)];
    if (std::isfinite(lo) && std::isfinite(up)) lo = up = (U(rng) < 0.5 ? lo : up);
    else if (std::isfinite(lo)) lo = lo + 0.5 * std::fabs(s[size_t(i)] - lo) + 0.1;
    else up = up - 0.5 * std::fabs(up - s[size_t(i)]) - 0.1;
    md.row_lower[size_t(i)] = lo;
    md.row_upper[size_t(i)] = up;
    ed.rows.push_back({i, lo, up});
  }
  return ed;
}

Edits fullEdits(const LpModel& md) {
  Edits full;
  full.full = true;
  full.colLower = md.col_lower.data();
  full.colUpper = md.col_upper.data();
  full.rowLower = md.row_lower.data();
  full.rowUpper = md.row_upper.data();
  return full;
}

// Proposed test 4: at a Cutoff (or limit) with shifts still active,
// checkpoint, run 3 edit rounds, activate.  The whole DualState (lists included) must equal
// the checkpoint, the eligible partition must match, and the next solve at
// the checkpoint's bounds must match a cold solve (status, or a
// prune-equivalent pair; equal objectives when both are Optimal).
void shiftCutoffRestore(const std::string& tag, std::mt19937& rng, LpModel& md, DualSimplex& ds,
                        double cutoff, const std::vector<double>& cl0, const std::vector<double>& cu0,
                        RandomStats& st) {
  Checkpoint cp;
  ds.checkpoint(cp);
  check(statesEqual(ds.state(), expanded(ds, cp)), tag + " lean checkpoint round trip");
  const LpModel saved = md;
  for (int k = 0; k < 3; ++k) {
    Edits ed = randomEdits(rng, md, ds, cl0, cu0);
    Request q;
    const Result r = ds.solve(ed, q);
    if (r.status == Status::kUnreliable) break;  // state invalid; activate still works
  }
  check(ds.activate(cp), tag + " shift-restore activate");
  check(statesEqual(ds.state(), expanded(ds, cp)), tag + " shift-restore: state differs from checkpoint");
  check(ds.checkEligible(), tag + " shift-restore: eligible partition inconsistent");
  md = saved;
  Request q;
  q.cutoff = cutoff;
  const Result warm = ds.solve(fullEdits(md), q);
  DualSimplex cold;
  cold.load(md);
  LpBasis none;
  const Result c = cold.solveFromBasis(none, q);
  ++st.shiftCutoffRestores;
  auto prunes = [&](const Result& r) {
    return r.status == Status::kCutoff || r.status == Status::kInfeasible ||
           (r.status == Status::kOptimal && r.objective > cutoff);
  };
  if (warm.status == Status::kUnreliable || c.status == Status::kUnreliable) return;
  const bool same = warm.status == c.status &&
                    (warm.status != Status::kOptimal ||
                     std::fabs(warm.objective - c.objective) <= 1e-7 * std::max(1.0, std::fabs(c.objective)));
  check(same || (prunes(warm) && prunes(c)),
        tag + " shift-restore next solve " + statusName(warm.status) + " " + fmt(warm.objective) +
            " vs cold " + statusName(c.status) + " " + fmt(c.objective));
}

void testRandomSeed(uint32_t seed, int trials, RandomStats& st) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> U(0, 1);
  for (int trial = 0; trial < trials; ++trial) {
    const int m = 2 + int(U(rng) * 40), n = 2 + int(U(rng) * 60);
    const bool bad = trial % 3 == 2;
    RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, bad);
    LpModel md = R.md;
    DualSimplex ds;
    std::string why;
    if (!ds.load(md, &why)) {
      check(false, "random load " + why);
      continue;
    }
    Request req;
    LpBasis none;
    Result r = ds.solveFromBasis(none, req);
    Reference ref = referenceSolve(md);
    const std::string tag = "random seed " + std::to_string(seed) + " trial " + std::to_string(trial) +
                            " m=" + std::to_string(m) + " n=" + std::to_string(n);
    checkResult(tag + " cold", md, ds, r, ref, inf, st);
    if (r.status != Status::kOptimal) continue;
    // Checkpoint the optimum, then warm edits.
    Checkpoint cp;
    ds.checkpoint(cp);
    check(statesEqual(ds.state(), expanded(ds, cp)), tag + " lean checkpoint round trip");
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper, rl0 = md.row_lower,
                              ru0 = md.row_upper;
    bool valid = true;
    for (int round = 0; round < 6 && valid; ++round) {
      const std::string rtag = tag + " warm round " + std::to_string(round);
      Edits ed = randomEdits(rng, md, ds, cl0, cu0);
      Request wreq;
      Reference wref = referenceSolve(md);
      const double cu = U(rng);
      if (cu < 0.3 && wref.status == HighsModelStatus::kOptimal) {
        // Far below the optimum (cutoff claims) or tight around it: the
        // minus side may prune, the plus side never may (proposed test 3).
        if (U(rng) < 0.5) {
          wreq.cutoff = wref.objective - 0.5 * std::max(1.0, std::fabs(wref.objective)) * U(rng);
        } else {
          ++st.tightCutoffs;
          wreq.cutoff = wref.objective + (U(rng) < 0.5 ? -1 : 1) * 1e-9 * (1 + std::fabs(wref.objective));
        }
      }
      Result wr;
      if (U(rng) < 0.2) {
        // Iteration limit 1..5 first: the limit result must export a
        // valid bound (or none), and the limit state must warm-start to
        // the uninterrupted answer.
        Request lreq = wreq;
        lreq.iterationLimit = 1 + int(U(rng) * 5);
        wr = ds.solve(ed, lreq);
        if (wr.status == Status::kIterationLimit) {
          ++st.limits;
          if (wr.objectiveIsBound) {
            ++st.limitBounds;
            const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
            check(wr.objective == wr.dualBound &&
                      L >= wr.objective - 1e-9 * (1 + std::fabs(wr.objective)),
                  rtag + " limit bound " + fmt(wr.objective) + " independent L " + fmt(L));
            if (wref.status == HighsModelStatus::kOptimal)
              check(wr.objective <= wref.objective + 1e-7 * (1 + std::fabs(wref.objective)),
                    rtag + " limit bound " + fmt(wr.objective) + " above native " + fmt(wref.objective));
          } else {
            check(wr.objective == -inf, rtag + " limit without bound exports " + fmt(wr.objective));
          }
          if (!ds.state().shifted.empty())
            shiftCutoffRestore(rtag + " at limit", rng, md, ds, wreq.cutoff, cl0, cu0, st);
          Edits none2;
          wr = ds.solve(none2, wreq);
        }
      } else {
        wr = ds.solve(ed, wreq);
      }
      checkResult(rtag, md, ds, wr, wref, wreq.cutoff, st);
      if (wr.status == Status::kUnreliable) {
        valid = false;  // the engine state is invalid after a decline
        break;
      }
      if (wr.status == Status::kCutoff && !ds.state().shifted.empty())
        shiftCutoffRestore(rtag, rng, md, ds, wreq.cutoff, cl0, cu0, st);
    }
    // Restore: vectors equal to the checkpoint, then solve at the original
    // bounds (full diff) reproduces the original optimum.
    check(ds.activate(cp), tag + " activate");
    check(statesEqual(ds.state(), expanded(ds, cp)), tag + " restored state equals checkpoint");
    check(ds.checkEligible(), tag + " restored eligible partition");
    ++st.restores;
    md.col_lower = cl0;
    md.col_upper = cu0;
    md.row_lower = rl0;
    md.row_upper = ru0;
    Result rr = ds.solve(fullEdits(md), req);
    check(rr.status == Status::kOptimal && rr.zeroPivot &&
              std::fabs(rr.objective - r.objective) <= 1e-9 * std::max(1.0, std::fabs(r.objective)),
          tag + " restore re-solve " + statusName(rr.status) + " " + fmt(rr.objective) +
              " vs " + fmt(r.objective));
  }
}

// M4d item 2: cold restores of a basis from ANOTHER node (pinned columns
// released, the tree's dual-infeasible starts) under each dual phase-1
// mode (0 shifts, 1 artificial bounds, 2 auxiliary problem, 3 adaptive), with random
// cutoffs and iteration limits (the limit state must export a valid bound
// or none and warm-start to the reference answer).  Every certificate is
// checked independently against the true bounds.
void testPhase1Restores() {
  std::uniform_real_distribution<double> U(0, 1);
  // Modes 4 / 5: the auxiliary phase 1 with every free column boxed
  // (4: mode 2 + phase1FreeBox on every LP; 5: the large-LP rule forced on
  // every LP: mode 3 with phase1LargeRows = 1 and phase1FreeBox = 2), on
  // LPs with free columns.
  for (int mode : {0, 1, 2, 3, 4, 5}) {
    std::mt19937 rng(9000u + uint32_t(mode));
    RandomStats st;
    const int before = g_failures;
    int phase1 = 0;
    int64_t freeBoxRuns = 0, resumes = 0, iterations = 0;
    const int trials = std::getenv("BEERS_TEST_LP_FUZZ") ? 1500 : 150;
    for (int trial = 0; trial < trials; ++trial) {
      const int m = 2 + int(U(rng) * 40), n = 2 + int(U(rng) * 60);
      RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, trial % 3 == 2);
      LpModel md = R.md;
      if (mode >= 4 && n >= 2) {
        // Free columns, half of them duplicates of another column with its
        // cost (d = 0 exactly while the original is basic: the free
        // nonbasics at d = 0 the free box is about).
        std::vector<double> c = md.col_cost, cl = md.col_lower, cu = md.col_upper;
        for (int j = 0; j < n; ++j) {
          if (U(rng) >= 0.15) continue;
          cl[size_t(j)] = -kLpInf;
          cu[size_t(j)] = kLpInf;
          if (U(rng) < 0.5) {
            const int k = (j + 1 + int(U(rng) * (n - 1))) % n;
            for (int i = 0; i < m; ++i) R.A.at(i, j) = R.A.at(i, k);
            c[size_t(j)] = c[size_t(k)];
          } else if (U(rng) < 0.4) {
            c[size_t(j)] = 0;
          }
        }
        md = toModel(R.A, c, cl, cu, md.row_lower, md.row_upper, md.offset);
      }
      DualSimplex ds;
      ds.config().dualPhase1 = mode == 4 ? 2 : mode == 5 ? 3 : mode;
      if (mode == 4) ds.config().phase1FreeBox = 1;
      if (mode == 5) {
        ds.config().phase1LargeRows = 1;
        ds.config().phase1FreeBox = 2;
      }
      if (!ds.load(md)) continue;
      // Node A: about a third of the columns pinned at their lower bound
      // (or 0), the rest as in the model.
      LpModel mdA = md;
      for (int j = 0; j < n; ++j)
        if (U(rng) < 0.2) {
          const double v = std::isfinite(md.col_lower[size_t(j)]) ? md.col_lower[size_t(j)] : 0.0;
          mdA.col_lower[size_t(j)] = mdA.col_upper[size_t(j)] = v;
        }
      Request req;
      LpBasis none;
      const Edits boundsA = fullEdits(mdA);
      const Result ra = ds.solveFromBasis(none, req, WeightMode::kExactIfSmall, &boundsA);
      if (ra.status != Status::kOptimal) continue;
      LpBasis basisA;
      ds.getBasis(basisA);
      // Node B: the original bounds (releases) plus a few random edits.
      const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
      if (U(rng) < 0.5) randomEdits(rng, md, ds, cl0, cu0);
      const Reference ref = referenceSolve(md);
      Request q;
      if (ref.status == HighsModelStatus::kOptimal && U(rng) < 0.5)
        q.cutoff = ref.objective + (U(rng) < 0.7 ? -1.0 : 1.0) * U(rng) * 0.3 * std::max(1.0, std::fabs(ref.objective));
      const bool limit = U(rng) < (mode == 5 ? 0.6 : 0.3);
      if (limit) q.iterationLimit = 1 + int(U(rng) * 6);
      const std::string tag = "phase1 mode " + std::to_string(mode) + " trial " + std::to_string(trial);
      const int64_t runs0 = ds.counters().phase1Runs + ds.counters().artificialSolves;
      const Edits boundsB = fullEdits(md);
      Result r = ds.solveFromBasis(basisA, q, WeightMode::kExactIfSmall, &boundsB);
      phase1 += ds.counters().phase1Runs + ds.counters().artificialSolves > runs0;
      if (r.status == Status::kIterationLimit) {
        ++st.limits;
        if (r.objectiveIsBound) {
          ++st.limitBounds;
          const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
          check(L >= r.objective - 1e-9 * (1 + std::fabs(r.objective)),
                tag + " limit bound " + fmt(r.objective) + " independent L " + fmt(L));
          if (ref.status == HighsModelStatus::kOptimal)
            check(r.objective <= ref.objective + 1e-7 * (1 + std::fabs(ref.objective)),
                  tag + " limit bound " + fmt(r.objective) + " above native " + fmt(ref.objective));
        } else {
          check(r.objective == -inf, tag + " limit without bound exports " + fmt(r.objective));
        }
        Request q2 = q;
        q2.iterationLimit = kLpCountInf;
        Edits nothing;
        r = ds.solve(nothing, q2);
      }
      checkResult(tag, md, ds, r, ref, q.cutoff, st);
      freeBoxRuns += ds.counters().phase1FreeBoxRuns;
      resumes += ds.counters().phase1Resumes;
      iterations += ds.counters().iterations;
    }
    if (mode >= 4) check(freeBoxRuns > 0, "phase1 mode " + std::to_string(mode) + ": no free-box phase-1 run");
    if (mode == 5) check(resumes > 0, "phase1 mode 5: no phase-1 resume after a limit");
    std::cout << "phase1 restores mode " << mode << ": trials=" << trials << " phase1_solves=" << phase1
              << " solves=" << st.solves << " optimal=" << st.optimal << " infeasible=" << st.infeasible
              << " cutoff=" << st.cutoffs << " unreliable=" << st.unreliable << " limits=" << st.limits
              << " (bounded " << st.limitBounds << ") freeBoxRuns=" << freeBoxRuns << " resumes=" << resumes
              << " iterations=" << iterations
              << " failures=" << g_failures - before << '\n';
  }
}

// Default: 160 trials of one seed (ctest).  BEERS_TEST_LP_FUZZ=1: 2000 trials of
// each of the seeds 1..6 (the review's fuzz); BEERS_TEST_LP_FUZZ_TRIALS and
// BEERS_TEST_LP_FUZZ_SEEDS (comma list) override.
// M4: blocked DSE weight seeding equals unit-BTRAN seeding, and a cold
// restore through eta exchanges (C1) answers like a refactor restore.
void testSeedAndExchange() {
  std::mt19937 rng(4242);
  std::uniform_real_distribution<double> U(0, 1);
  RandomStats st;
  int exchanged = 0;
  for (int trial = 0; trial < 300; ++trial) {
    const int m = 2 + int(U(rng) * 60), n = 2 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, trial % 3 == 2);
    LpModel md = R.md;
    DualSimplex ds;
    if (!ds.load(md)) continue;
    Request req;
    LpBasis none;
    Result r = ds.solveFromBasis(none, req);
    if (r.status != Status::kOptimal) continue;
    const std::string tag = "seed/exchange trial " + std::to_string(trial);
    LpBasis b1;
    ds.getBasis(b1);
    ds.config().seedMode = 1;
    check(ds.installBasis(b1, WeightMode::kExact), tag + " install block");
    std::vector<double> w1(ds.state().w.data(), ds.state().w.data() + ds.numRow());
    ds.config().seedMode = 2;
    check(ds.installBasis(b1, WeightMode::kExact), tag + " install unit");
    double diff = 0;
    for (int i = 0; i < ds.numRow(); ++i)
      diff = std::max(diff, std::fabs(w1[size_t(i)] - ds.state().w[size_t(i)]) /
                                std::max(1.0, std::fabs(ds.state().w[size_t(i)])));
    check(diff <= 1e-9, tag + " block vs unit weights " + std::to_string(diff));
    ds.config().seedMode = 0;
    // Move to another basis by warm edits, then cold-restore b1 (with the
    // original bounds) from that live state: exchange path vs a fresh
    // engine's refactor path.
    r = ds.solveFromBasis(b1, req);
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 3; ++round) {
      Edits ed = randomEdits(rng, moved, ds, cl0, cu0);
      ds.solve(ed, req);
      if (!ds.hasState()) break;
    }
    if (!ds.hasState()) continue;
    Edits full;
    full.full = true;
    full.colLower = md.col_lower.data();
    full.colUpper = md.col_upper.data();
    full.rowLower = md.row_lower.data();
    full.rowUpper = md.row_upper.data();
    const int64_t before = ds.counters().coldExchanges;
    const Result ra = ds.solveFromBasis(b1, req, WeightMode::kExactIfSmall, &full);
    exchanged += int(ds.counters().coldExchanges - before);
    DualSimplex fresh;
    fresh.config().exchangeRestore = false;
    fresh.load(md);
    const Result rb = fresh.solveFromBasis(b1, req, WeightMode::kExactIfSmall, &full);
    if (ra.status == Status::kUnreliable || rb.status == Status::kUnreliable) continue;
    check(ra.status == rb.status, tag + " exchange vs refactor status");
    if (ra.status == Status::kOptimal && rb.status == Status::kOptimal)
      check(std::fabs(ra.objective - rb.objective) <= 1e-7 * std::max(1.0, std::fabs(rb.objective)),
            tag + " exchange vs refactor objective");
    if (ra.status == Status::kOptimal) {
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
      check(k.ok(), tag + " exchange KKT " + k.str());
    }
  }
  check(exchanged > 20, "seed/exchange: exchange path exercised " + std::to_string(exchanged));
  std::cout << "seed/exchange: exchange restores " << exchanged << '\n';
}

// PRICE in the column regime (rho >= 10% dense) taken row-wise over the
// ascending rho rows must give bitwise the column pass's alphaRow, hence
// identical pivots: two engines, row pass forced vs off, run the same cold
// solve and warm edit rounds (incl. fixings, whose columns may still sit in
// the eligible row lists) and must agree on status, iterations and the
// objective bits.
void testPriceRowsBitwise() {
  std::mt19937 rng(5150);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t rowPasses = 0;
  int compared = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    DualSimplex a, b;
    a.config().priceAscendingRows = true;
    a.config().priceRowsShare = 1e30;  // every column-regime PRICE row-wise
    b.config().priceAscendingRows = false;
    if (!a.load(md) || !b.load(md)) continue;
    if (!a.data().rowSortedColumns()) continue;
    Request req;
    LpBasis none;
    Result ra = a.solveFromBasis(none, req), rb = b.solveFromBasis(none, req);
    const std::string tag = "price-rows trial " + std::to_string(trial);
    auto same = [&](const Result& x, const Result& y, const std::string& t) {
      check(x.status == y.status && x.iterations == y.iterations &&
                std::memcmp(&x.objective, &y.objective, sizeof(double)) == 0,
            t + ": " + statusName(x.status) + "/" + statusName(y.status) + " it " +
                std::to_string(x.iterations) + "/" + std::to_string(y.iterations) + " obj " +
                fmt(x.objective) + "/" + fmt(y.objective));
      // The updated reduced costs carry every PRICE result of the solve.
      if (a.hasState() && b.hasState()) {
        const size_t nv = size_t(a.numCol() + a.numRow());
        check(std::memcmp(a.state().d.data(), b.state().d.data(), nv * sizeof(double)) == 0 &&
                  std::memcmp(a.state().x.data(), b.state().x.data(), nv * sizeof(double)) == 0,
              t + ": d / x bits differ");
      }
    };
    same(ra, rb, tag + " cold");
    if (ra.status != Status::kOptimal || !a.hasState() || !b.hasState()) continue;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 6; ++round) {
      Edits ed = randomEdits(rng, moved, a, cl0, cu0);
      ra = a.solve(ed, req);
      rb = b.solve(ed, req);
      same(ra, rb, tag + " warm " + std::to_string(round));
      if (!a.hasState() || !b.hasState()) break;
    }
    ++compared;
    rowPasses += a.counters().priceRowsAscending;
    check(b.counters().priceRowsAscending == 0, tag + ": row pass ran while off");
  }
  check(rowPasses > 0, "price-rows: the row pass never ran");
  std::cout << "price-rows: lps=" << compared << " rowPasses=" << rowPasses << '\n';
}

// The column-dual export sums the fixed columns row-wise over the rows
// with y_i != 0 (forced here: fixedRowwiseShare = 0) and the dual exports
// multiply by the exact inverse scales.  Every entry must equal the
// column-wise sum c_j - sum_e y_{r_e} a_e divided by the scale, bit for bit;
// some fixed columns carry c_j = -0 (the export sums those column-wise).
void testExportRowwiseBitwise() {
  std::mt19937 rng(6363);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t exports = 0, rowwise = 0, fixedEntries = 0, negZeroFixed = 0, exactScales = 0, lps = 0;
  for (int trial = 0; trial < 150; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    for (int j = 0; j < n; ++j)
      if (U(rng) < 0.15) md.col_cost[size_t(j)] = -0.0;
    DualSimplex a;
    a.config().fixedRowwiseShare = 0;
    a.config().fixedRowwiseTry = 0;
    if (!a.load(md)) continue;
    ++lps;
    exactScales += a.inverseScalesExact();
    const std::string tag = "export-rowwise trial " + std::to_string(trial);
    auto compare = [&](const std::string& t) {
      const DualState& s = a.state();
      const LpData& lp = a.data();
      const int nc = a.numCol(), mr = a.numRow();
      std::vector<double> cd, rd;
      a.exportColDuals(s, cd);
      a.exportRowDuals(s, rd);
      ++exports;
      const int32_t* const cs = lp.colStart();
      const int32_t* const ri = lp.rowIndex();
      const double* const cv = lp.colValue();
      for (int j = 0; j < nc; ++j) {
        const uint8_t st = s.status[size_t(j)];
        double ref = 0.0;
        if (st != kVarBasic) {
          double dj = s.d[size_t(j)];
          if (st == kVarFixed) {
            ++fixedEntries;
            const double c = s.cost[size_t(j)];
            if (c == 0 && std::signbit(c)) ++negZeroFixed;
            dj = c;
            for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
              const size_t li = size_t(nc + ri[e]);
              dj -= (s.d[li] - s.cost[li]) * cv[e];
            }
          }
          ref = dj / lp.positionScale(j);
        }
        check(std::memcmp(&ref, &cd[size_t(j)], sizeof(double)) == 0,
              t + ": column " + std::to_string(j) + " " + fmt(cd[size_t(j)]) + " vs " + fmt(ref));
      }
      for (int i = 0; i < mr; ++i) {
        const size_t v = size_t(nc + i);
        const double ref = (s.d[v] - s.cost[v]) / lp.positionScale(int(v));
        check(std::memcmp(&ref, &rd[size_t(i)], sizeof(double)) == 0, t + ": row " + std::to_string(i));
      }
    };
    Request req;
    LpBasis none;
    a.solveFromBasis(none, req);
    if (!a.hasState()) continue;
    compare(tag + " cold");
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 8; ++round) {
      Edits ed = randomEdits(rng, moved, a, cl0, cu0);
      a.solve(ed, req);
      if (!a.hasState()) break;
      compare(tag + " warm " + std::to_string(round));
    }
    rowwise += a.fixedRowwiseExports();
  }
  check(rowwise > 0 && fixedEntries > 0, "export-rowwise: the row-wise path never ran on a fixed column");
  check(negZeroFixed > 0, "export-rowwise: no fixed column with c_j = -0");
  check(exactScales == lps, "export-rowwise: inverse scales not exact on every LP");
  std::cout << "export-rowwise: lps=" << lps << " exports=" << exports << " rowwise=" << rowwise
            << " fixedEntries=" << fixedEntries << " negZeroFixed=" << negZeroFixed << '\n';
}

// The tie-ladder gate (tiePerturbedMinInfeas).  Engine a gates every
// entry-perturbed solve (threshold 1), engine b never (0, the old ladder);
// same LPs, same edits.  The gate must fire on a and never on b, and the
// two must agree on every outcome (status; objectives when both Optimal).
void testTieLadderGate() {
  std::mt19937 rng(1616);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t gated = 0, ladderA = 0, ladderB = 0;
  int compared = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    // Dual degeneracy: most columns cost-free (the dual block of a KKT
    // model), so ratio-test ties are common and the ladder has work.
    for (int j = 0; j < n; ++j)
      if (U(rng) < 0.7) md.col_cost[size_t(j)] = 0;
    DualSimplex a, b;
    a.config().tiePerturbedMinInfeas = 1;
    b.config().tiePerturbedMinInfeas = 0;
    if (!a.load(md) || !b.load(md)) continue;
    Request req;
    LpBasis none;
    Result ra = a.solveFromBasis(none, req), rb = b.solveFromBasis(none, req);
    const std::string tag = "tie-gate trial " + std::to_string(trial);
    auto agree = [&](const Result& x, const Result& y, const std::string& t) {
      if (x.status == Status::kUnreliable || y.status == Status::kUnreliable) return;
      check(x.status == y.status, t + ": " + statusName(x.status) + "/" + statusName(y.status));
      if (x.status == Status::kOptimal && y.status == Status::kOptimal)
        check(std::fabs(x.objective - y.objective) <= 1e-7 * std::max(1.0, std::fabs(y.objective)),
              t + ": objective " + fmt(x.objective) + " / " + fmt(y.objective));
    };
    agree(ra, rb, tag + " cold");
    if (ra.status != Status::kOptimal || rb.status != Status::kOptimal) continue;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 8; ++round) {
      Edits ed = randomEdits(rng, moved, b, cl0, cu0);
      ra = a.solve(ed, req);
      rb = b.solve(ed, req);
      agree(ra, rb, tag + " warm " + std::to_string(round));
      if (!a.hasState() || !b.hasState()) break;
    }
    ++compared;
    gated += a.counters().tieLadderGated;
    ladderA += a.counters().tieLadderSolves;
    ladderB += b.counters().tieLadderSolves;
    check(b.counters().tieLadderGated == 0, tag + ": gate fired at threshold 0");
  }
  check(gated > 0, "tie-gate: the gate never fired");
  check(ladderA < ladderB, "tie-gate: the gate kept every ladder");
  std::cout << "tie-gate: lps=" << compared << " gated=" << gated << " ladderSolves=" << ladderA << "/" << ladderB
            << '\n';
}

// The pinned-step ladder gate (tiePinnedGate) with the sparse-column
// tie-break (the large-LP rule on every LP: tiePinnedMinRows 0).  Engine a
// runs both, engine b neither; same LPs
// (cost-free columns and free columns, so the ratio test meets zero-ratio
// free candidates), same edits.  The gate must fire on a and never on b,
// and the two must agree on every outcome.
void testTiePinnedGate() {
  std::mt19937 rng(1919);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t pinned = 0, ladderA = 0, ladderB = 0, largeTies = 0;
  int compared = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    for (int j = 0; j < n; ++j) {
      if (U(rng) < 0.7) md.col_cost[size_t(j)] = 0;
      if (md.col_cost[size_t(j)] == 0 && U(rng) < 0.15) {
        md.col_lower[size_t(j)] = -kLpInf;
        md.col_upper[size_t(j)] = kLpInf;
      }
    }
    DualSimplex a, b, c;
    a.config().tiePinnedGate = true;
    a.config().tiePinnedMinRows = 0;
    b.config().tiePinnedGate = false;
    a.config().perturbAfterDegenerate = 0;
    b.config().perturbAfterDegenerate = 0;
    // c: the gate with the many-free refinement.
    c.config().tiePinnedGate = true;
    c.config().tiePinnedMinRows = 0;
    c.config().perturbAfterDegenerate = 0;
    c.config().tiePinnedMaxFree = 1;
    if (!a.load(md) || !b.load(md) || !c.load(md)) continue;
    Request req;
    LpBasis none;
    Result ra = a.solveFromBasis(none, req), rb = b.solveFromBasis(none, req);
    Result rc = c.solveFromBasis(none, req);
    const std::string tag = "tie-pinned trial " + std::to_string(trial);
    auto agree = [&](const Result& x, const Result& y, const std::string& t) {
      if (x.status == Status::kUnreliable || y.status == Status::kUnreliable) return;
      check(x.status == y.status, t + ": " + statusName(x.status) + "/" + statusName(y.status));
      if (x.status == Status::kOptimal && y.status == Status::kOptimal)
        check(std::fabs(x.objective - y.objective) <= 1e-7 * std::max(1.0, std::fabs(y.objective)),
              t + ": objective " + fmt(x.objective) + " / " + fmt(y.objective));
    };
    agree(ra, rb, tag + " cold");
    agree(rc, rb, tag + " cold (refined)");
    if (ra.status != Status::kOptimal || rb.status != Status::kOptimal) continue;
    const bool withC = rc.status == Status::kOptimal;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 8; ++round) {
      Edits ed = randomEdits(rng, moved, b, cl0, cu0);
      ra = a.solve(ed, req);
      rb = b.solve(ed, req);
      agree(ra, rb, tag + " warm " + std::to_string(round));
      if (withC && c.hasState()) {
        rc = c.solve(ed, req);
        agree(rc, rb, tag + " warm (refined) " + std::to_string(round));
      }
      if (!a.hasState() || !b.hasState()) break;
    }
    ++compared;
    largeTies += c.counters().tiePinnedLargeTies;
    pinned += a.counters().tiePinnedSkips;
    ladderA += a.counters().tieLadderIterations;
    ladderB += b.counters().tieLadderIterations;
    check(b.counters().tiePinnedSkips == 0, tag + ": pinned gate fired while off");
  }
  check(pinned > 0, "tie-pinned: the gate never fired");
  check(largeTies > 0, "tie-pinned: the refinements never overruled a pin");
  std::cout << "tie-pinned: lps=" << compared << " pinnedSkips=" << pinned << " ladderIterations=" << ladderA << "/"
            << ladderB << " refinedOverrules=" << largeTies << '\n';
}

void testRandom() {
  std::vector<uint32_t> seeds = {20261018u};
  int trials = 160;
  if (std::getenv("BEERS_TEST_LP_FUZZ")) {
    seeds = {1, 2, 3, 4, 5, 6};
    trials = 2000;
  }
  if (const char* t = std::getenv("BEERS_TEST_LP_FUZZ_TRIALS")) trials = std::atoi(t);
  if (const char* sl = std::getenv("BEERS_TEST_LP_FUZZ_SEEDS")) {
    seeds.clear();
    std::stringstream ss(sl);
    std::string item;
    while (std::getline(ss, item, ',')) seeds.push_back(uint32_t(std::stoul(item)));
  }
  for (uint32_t seed : seeds) {
    RandomStats st;
    const int before = g_failures;
    testRandomSeed(seed, trials, st);
    std::cout << "random seed " << seed << " trials=" << trials << ": solves=" << st.solves
              << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " cutoff=" << st.cutoffs
              << " unreliable=" << st.unreliable << " tolerance_level=" << st.toleranceLevel
              << " native_contradicted=" << st.nativeContradicted << " limits=" << st.limits
              << " (bounded " << st.limitBounds << ") tight_cutoffs=" << st.tightCutoffs
              << " shift_cutoff_restores=" << st.shiftCutoffRestores << " restores=" << st.restores
              << " failures=" << g_failures - before << '\n';
  }
}


// ---- cost edits and primal phase 2 (M6a) --------------------------------------

// Random cost edits of one round (applied to md): 1..6 columns, each to 0,
// 1 (in the column's cost units), its original cost, a fresh random cost
// or (allowUnbounded) a cost pointing at an unboxed side.
std::vector<CostEdit> randomCostEdits(std::mt19937& rng, LpModel& md, const std::vector<double>& c0,
                                         bool allowUnbounded) {
  std::uniform_real_distribution<double> U(0, 1);
  std::vector<CostEdit> out;
  const int n = md.num_col;
  const int ne = 1 + int(U(rng) * 6);
  for (int e = 0; e < ne; ++e) {
    const int j = int(U(rng) * n);
    const double unit = c0[size_t(j)] != 0 ? std::fabs(c0[size_t(j)]) : 1.0;
    const double lo = md.col_lower[size_t(j)], up = md.col_upper[size_t(j)];
    const double kind = U(rng);
    double c;
    if (kind < 0.25) c = 0;
    else if (kind < 0.45) c = unit;
    else if (kind < 0.6) c = c0[size_t(j)];
    else if (kind < 0.9) c = std::round(U(rng) * 20 - 10) * unit * 0.1;
    else c = -unit;
    // Keep the LP bounded unless asked: a cost may only point at a finite side.
    if (!allowUnbounded) {
      if (c < 0 && !std::isfinite(up)) c = -c;
      if (c > 0 && !std::isfinite(lo)) c = std::isfinite(up) ? -c : 0.0;
    }
    md.col_cost[size_t(j)] = c;
    out.push_back({LpIndex(j), c});
  }
  return out;
}

// ---- limits as statuses, objective sense ---------------------------------------

// The maximize twin of a minimize model: costs and offset negated.
LpModel maximizeTwin(const LpModel& md) {
  LpModel mx = md;
  mx.sense = LpSense::kMaximize;
  for (double& c : mx.col_cost) c = -c;
  mx.offset = -md.offset;
  return mx;
}

bool sameBasis(const LpBasis& a, const LpBasis& b) {
  return a.valid == b.valid && a.col_status == b.col_status && a.row_status == b.row_status;
}

// Equal statuses, except the side of a fixed variable (lower == upper),
// which the native solver takes from its dual's sign.
bool sameBasisUpToFixed(const LpModel& md, const LpBasis& a, const LpBasis& b) {
  if (a.valid != b.valid || a.col_status.size() != b.col_status.size() || a.row_status.size() != b.row_status.size())
    return false;
  auto same = [](LpBasisStatus x, LpBasisStatus y, bool fixed) {
    if (x == y) return true;
    const bool sides = (x == LpBasisStatus::kLower || x == LpBasisStatus::kUpper) &&
                       (y == LpBasisStatus::kLower || y == LpBasisStatus::kUpper);
    return fixed && sides;
  };
  for (size_t j = 0; j < a.col_status.size(); ++j)
    if (!same(a.col_status[j], b.col_status[j], md.col_lower[j] == md.col_upper[j])) return false;
  for (size_t i = 0; i < a.row_status.size(); ++i)
    if (!same(a.row_status[i], b.row_status[i], md.row_lower[i] == md.row_upper[i])) return false;
  return true;
}

// Native reference of a model in its own sense, with duals and basis;
// start (optional): the basis the native solve starts from.
struct SenseReference {
  HighsModelStatus status = HighsModelStatus::kNotset;
  double objective = 0;
  std::vector<double> colDual, rowDual;
  LpBasis basis;
};
SenseReference senseReference(const LpModel& md, const LpBasis* start = nullptr) {
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("solver", "simplex");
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
  if (start) {
    HighsBasis hb;
    auto map = [](LpBasisStatus s) {
      switch (s) {
        case LpBasisStatus::kBasic:
          return HighsBasisStatus::kBasic;
        case LpBasisStatus::kUpper:
          return HighsBasisStatus::kUpper;
        case LpBasisStatus::kZero:
          return HighsBasisStatus::kZero;
        default:
          return HighsBasisStatus::kLower;
      }
    };
    for (LpBasisStatus s : start->col_status) hb.col_status.push_back(map(s));
    for (LpBasisStatus s : start->row_status) hb.row_status.push_back(map(s));
    hb.valid = true;
    h.setBasis(hb);
  }
  h.run();
  SenseReference r;
  r.status = h.getModelStatus();
  r.objective = h.getInfo().objective_function_value;
  if (r.status == HighsModelStatus::kOptimal) {
    r.colDual = h.getSolution().col_dual;
    r.rowDual = h.getSolution().row_dual;
    const HighsBasis& hb = h.getBasis();
    auto map = [](HighsBasisStatus s) {
      switch (s) {
        case HighsBasisStatus::kBasic:
          return LpBasisStatus::kBasic;
        case HighsBasisStatus::kUpper:
          return LpBasisStatus::kUpper;
        case HighsBasisStatus::kZero:
          return LpBasisStatus::kZero;
        default:
          return LpBasisStatus::kLower;
      }
    };
    for (HighsBasisStatus s : hb.col_status) r.basis.col_status.push_back(map(s));
    for (HighsBasisStatus s : hb.row_status) r.basis.row_status.push_back(map(s));
    r.basis.valid = hb.valid;
  }
  return r;
}

// Every export of the maximize engine against its minimize twin: the
// engines run the same internal LP, so values and the basis are equal and
// the objective, bound, duals, reduced costs and costs are the negated
// ones, bit for bit.
void checkTwinExports(const std::string& tag, const LpModel& md, const DualSimplex& lo, const DualSimplex& hi,
                      const Result& rl, const Result& rh) {
  check(rl.status == rh.status, tag + ": status " + statusName(rl.status) + " / " + statusName(rh.status));
  check(rl.iterations == rh.iterations, tag + ": iterations");
  check(rh.objective == -rl.objective, tag + ": objective " + fmt(rl.objective) + " / " + fmt(rh.objective));
  check(rh.objectiveIsBound == rl.objectiveIsBound, tag + ": objectiveIsBound");
  check(rh.dualBound == -rl.dualBound, tag + ": dualBound");
  check(hi.objective() == -lo.objective() && hi.dualBound() == -lo.dualBound(), tag + ": accessors");
  check(rh.hasRay == rl.hasRay, tag + ": hasRay");
  if (!lo.hasState() || !hi.hasState()) {
    check(lo.hasState() == hi.hasState(), tag + ": state");
    return;
  }
  std::vector<double> xl, xh, sl, sh, dl, dh, yl, yh;
  lo.getColValues(xl);
  hi.getColValues(xh);
  lo.getRowValues(sl);
  hi.getRowValues(sh);
  lo.getColDuals(dl);
  hi.getColDuals(dh);
  lo.getRowDuals(yl);
  hi.getRowDuals(yh);
  check(xl == xh && sl == sh, tag + ": primal values");
  bool duals = true;
  for (size_t j = 0; j < dl.size(); ++j) duals = duals && dh[j] == -dl[j];
  for (size_t i = 0; i < yl.size(); ++i) duals = duals && yh[i] == -yl[i];
  check(duals, tag + ": duals negated");
  // The state exports (the tree's path) and the per-index ones.
  std::vector<double> el, eh, fl, fh;
  lo.exportColDuals(lo.state(), el);
  hi.exportColDuals(hi.state(), eh);
  lo.exportRowDuals(lo.state(), fl);
  hi.exportRowDuals(hi.state(), fh);
  bool exports = true;
  for (size_t j = 0; j < el.size(); ++j)
    exports = exports && eh[j] == -el[j] && hi.exportColDual(hi.state(), int(j)) == -lo.exportColDual(lo.state(), int(j));
  for (size_t i = 0; i < fl.size(); ++i)
    exports = exports && fh[i] == -fl[i] && hi.exportRowDual(hi.state(), int(i)) == -lo.exportRowDual(lo.state(), int(i));
  for (int j = 0; j < md.num_col; ++j) exports = exports && hi.colCost(j) == -lo.colCost(j);
  check(exports, tag + ": state exports and costs negated");
  LpBasis bl, bh;
  lo.getBasis(bl);
  hi.getBasis(bh);
  check(sameBasis(bl, bh), tag + ": basis");
  if (rl.status == Status::kInfeasible && rl.hasRay) {
    LpSparseVector wl, wh;
    lo.farkasRay(wl);
    hi.farkasRay(wh);
    bool same = wl.count == wh.count;
    for (int k = 0; same && k < wl.count; ++k) same = wl.index[size_t(k)] == wh.index[size_t(k)];
    for (int k = 0; same && k < wl.count; ++k)
      same = wl.array[size_t(wl.index[size_t(k)])] == wh.array[size_t(wh.index[size_t(k)])];
    check(same, tag + ": Farkas ray unchanged by the sense");
  }
}

// A maximize LP against its negated minimize twin: Optimal (objective,
// primal, duals, reduced costs, basis; and against the native solver in
// the maximize sense), a cutoff in the caller's sense, an iteration limit
// with its bound, cost edits in the caller's sense, and an infeasible
// node with its ray.
void testMaximizeTwin() {
  std::mt19937 rng(20261120);
  int optimal = 0, nativeDuals = 0, cutoffs = 0, infeasible = 0, limits = 0;
  for (int trial = 0; trial < 24; ++trial) {
    const int m = 6 + trial % 9, n = 8 + (trial * 5) % 13;
    RandomLp R = makeRandom(rng, m, n, 0.4, trial % 3 == 2);
    const LpModel& md = R.md;
    const LpModel mx = maximizeTwin(md);
    const std::string tag = "max-twin " + std::to_string(trial);
    DualSimplex lo, hi;
    std::string why;
    check(lo.load(md, &why), tag + ": load min " + why);
    check(hi.load(mx, &why) && hi.maximize() && !lo.maximize(), tag + ": load max " + why);
    LpBasis slack;
    Request req;
    const Result rl = lo.solveFromBasis(slack, req);
    const Result rh = hi.solveFromBasis(slack, req);
    checkTwinExports(tag + " cold", md, lo, hi, rl, rh);
    if (rl.status != Status::kOptimal) continue;
    ++optimal;
    {
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, lo);
      check(k.ok(1e-7), tag + ": kkt of the twin " + k.str());
    }
    // Independent of the twin: the native solver in the maximize sense.
    const SenseReference ref = senseReference(mx);
    check(ref.status == HighsModelStatus::kOptimal &&
              std::fabs(ref.objective - rh.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective)),
          tag + ": native maximize objective " + fmt(ref.objective) + " engine " + fmt(rh.objective));
    LpBasis bh;
    hi.getBasis(bh);
    // The native solve started from the engine's optimal basis.
    const SenseReference at = senseReference(mx, &bh);
    if (at.status == HighsModelStatus::kOptimal && sameBasisUpToFixed(mx, bh, at.basis)) {
      // One basis, one dual solution: the sign convention is native's.
      std::vector<double> d, y;
      hi.getColDuals(d);
      hi.getRowDuals(y);
      bool ok = true;
      for (int j = 0; j < md.num_col; ++j)
        ok = ok && std::fabs(d[size_t(j)] - at.colDual[size_t(j)]) <= 1e-7 * (1 + std::fabs(at.colDual[size_t(j)]));
      for (int i = 0; i < md.num_row; ++i)
        ok = ok && std::fabs(y[size_t(i)] - at.rowDual[size_t(i)]) <= 1e-7 * (1 + std::fabs(at.rowDual[size_t(i)]));
      check(ok, tag + ": duals as native's in the maximize sense");
      ++nativeDuals;
    }
    // Cutoff in the caller's sense: min stops above C, max below -C.
    {
      DualSimplex lo2, hi2;
      lo2.load(md);
      hi2.load(mx);
      Request cl, ch;
      cl.cutoff = rl.objective - 0.5 * (1 + std::fabs(rl.objective));
      ch.cutoff = -cl.cutoff;
      const Result a = lo2.solveFromBasis(slack, cl);
      const Result b = hi2.solveFromBasis(slack, ch);
      checkTwinExports(tag + " cutoff", md, lo2, hi2, a, b);
      if (b.status == Status::kCutoff) {
        ++cutoffs;
        check(b.objective < ch.cutoff && b.objectiveIsBound, tag + ": max cutoff bound below the cutoff");
        check(b.objective >= rh.objective - 1e-7 * (1 + std::fabs(rh.objective)),
              tag + ": max cutoff bound above the optimum");
      }
      // A cutoff the optimum does not pass: Optimal in both senses.
      Request far;
      far.cutoff = -(rl.objective + 1 + std::fabs(rl.objective));
      DualSimplex hi3;
      hi3.load(mx);
      check(hi3.solveFromBasis(slack, far).status == Status::kOptimal, tag + ": max cutoff not passed");
    }
    // Iteration limit: the bound of the limit in the caller's sense.
    if (rl.iterations > 1) {
      DualSimplex lo2, hi2;
      lo2.load(md);
      hi2.load(mx);
      Request lim;
      lim.iterationLimit = 1;
      const Result a = lo2.solveFromBasis(slack, lim);
      const Result b = hi2.solveFromBasis(slack, lim);
      checkTwinExports(tag + " limit", md, lo2, hi2, a, b);
      check(b.status == Status::kIterationLimit && !b.internalCap, tag + ": max iteration limit");
      if (b.objectiveIsBound) {
        ++limits;
        check(b.objective >= rh.objective - 1e-7 * (1 + std::fabs(rh.objective)), tag + ": max limit upper bound");
      }
      const Result a2 = lo2.solve(Edits(), Request());
      const Result b2 = hi2.solve(Edits(), Request());
      checkTwinExports(tag + " limit resumed", md, lo2, hi2, a2, b2);
    }
    // Cost edits in the caller's sense (sparse list and full array), warm.
    {
      Edits el, eh;
      for (int j = 0; j < md.num_col; j += 3) {
        const double c = md.col_cost[size_t(j)] + double((j % 5) - 2);
        el.costs.push_back({j, c});
        eh.costs.push_back({j, -c});
      }
      const Result a = lo.solve(el, req);
      const Result b = hi.solve(eh, req);
      checkTwinExports(tag + " cost edits", md, lo, hi, a, b);
      std::vector<double> cl(md.col_cost), ch(mx.col_cost);
      for (int j = 1; j < md.num_col; j += 2) {
        cl[size_t(j)] -= 1;
        ch[size_t(j)] += 1;
      }
      Edits fl, fh;
      fl.colCost = cl.data();
      fh.colCost = ch.data();
      const Result a2 = lo.solve(fl, req);
      const Result b2 = hi.solve(fh, req);
      checkTwinExports(tag + " full costs", md, lo, hi, a2, b2);
    }
    // Infeasible: the first row's bounds swapped past each other's range.
    {
      LpModel inf0 = md;
      double rowMax = 0, rowMin = 0;
      for (int j = 0; j < md.num_col; ++j)
        for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
          if (md.a_index[size_t(e)] == 0) {
            const double a = md.a_value[size_t(e)];
            const double l = md.col_lower[size_t(j)], u = md.col_upper[size_t(j)];
            rowMax += a > 0 ? a * u : a * l;
            rowMin += a > 0 ? a * l : a * u;
          }
      if (!std::isfinite(rowMax)) continue;
      inf0.row_lower[0] = rowMax + 1 + std::fabs(rowMax);
      inf0.row_upper[0] = inf;
      (void)rowMin;
      const LpModel infMax = maximizeTwin(inf0);
      DualSimplex lo2, hi2;
      lo2.load(inf0);
      hi2.load(infMax);
      const Result a = lo2.solveFromBasis(slack, req);
      const Result b = hi2.solveFromBasis(slack, req);
      checkTwinExports(tag + " infeasible", md, lo2, hi2, a, b);
      check(b.status == Status::kInfeasible && b.objective == -inf && b.objectiveIsBound,
            tag + ": max infeasible is -inf " + statusName(b.status));
      if (b.status == Status::kInfeasible) {
        ++infeasible;
        check(farkasCheck(infMax, infMax.col_lower, infMax.col_upper, infMax.row_lower, infMax.row_upper, hi2),
              tag + ": max Farkas certificate");
      }
    }
  }
  std::cout << "max-twin: optimal=" << optimal << " native_duals=" << nativeDuals << " cutoffs=" << cutoffs
            << " limits=" << limits << " infeasible=" << infeasible << '\n';
  check(optimal >= 12 && nativeDuals >= 12 && cutoffs >= 6 && limits >= 6 && infeasible >= 6, "max-twin: coverage");
}

// A random LP that needs at least minIterations from the slack basis.
LpModel longRandom(uint32_t seed, int m, int n, LpCount minIterations, Result* full) {
  std::mt19937 rng(seed);
  for (int attempt = 0; attempt < 50; ++attempt) {
    RandomLp R = makeRandom(rng, m, n, 0.3, false);
    DualSimplex ds;
    ds.load(R.md);
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    if (r.status == Status::kOptimal && r.iterations >= minIterations) {
      if (full) *full = r;
      return R.md;
    }
  }
  check(false, "longRandom: no LP of the length found");
  return LpModel();
}

// An interrupt is a status: Interrupted with a valid basis and L(y) when
// finite, from which a continued solve reaches the optimum.
void testInterruptStatus() {
  Result full;
  const LpModel md = longRandom(77, 40, 50, 40, &full);
  if (md.num_col == 0) return;
  for (int sense = 0; sense < 2; ++sense) {
    const LpModel model = sense ? maximizeTwin(md) : md;
    const double optimum = sense ? -full.objective : full.objective;
    const std::string tag = std::string("interrupt ") + (sense ? "max" : "min");
    DualSimplex ds;
    ds.load(model);
    std::atomic<bool> flag(true);
    Request req;
    req.interrupt = &flag;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    check(r.status == Status::kInterrupted && r.reason == Decline::kNone,
          tag + ": status " + statusName(r.status) + " (" + declineName(r.reason) + ")");
    check(r.iterations == 15, tag + ": polled every 16 iterations, " + std::to_string(r.iterations));
    LpBasis b;
    ds.getBasis(b);
    check(ds.hasState() && b.valid, tag + ": valid basis");
    if (r.objectiveIsBound)
      check(sense ? r.objective >= optimum - 1e-7 * (1 + std::fabs(optimum))
                  : r.objective <= optimum + 1e-7 * (1 + std::fabs(optimum)),
            tag + ": bound " + fmt(r.objective) + " vs optimum " + fmt(optimum));
    // Continued warm from the interrupted state, and cold from its basis.
    const Result c = ds.solve(Edits(), Request());
    check(c.status == Status::kOptimal &&
              std::fabs(c.objective - optimum) <= 1e-9 * std::max(1.0, std::fabs(optimum)),
          tag + ": continued " + statusName(c.status) + " " + fmt(c.objective) + " vs " + fmt(optimum));
    DualSimplex again;
    again.load(model);
    const Result d = again.solveFromBasis(b, Request());
    check(d.status == Status::kOptimal &&
              std::fabs(d.objective - optimum) <= 1e-9 * std::max(1.0, std::fabs(optimum)),
          tag + ": cold from the interrupted basis " + statusName(d.status));
  }
}

// Request::exactWeightsAfter: an engine with the approximate weight update
// that reaches the count seeds exact weights and continues with the exact
// update.  The weights at the end are then the edge norms (the approximate
// update leaves them off), the optimum is the unlimited solve's, a solve
// that ends before the count and an engine with the exact update are not
// touched (bitwise the solve without the field), and the next solve starts
// with the approximate update again.
void testExactWeightsAfter() {
  Result full;
  const LpModel md = longRandom(123, 60, 90, 60, &full);
  if (md.num_col == 0) return;
  auto solve = [&](int update, LpCount after, DualSimplex& ds) {
    ds.config().weightUpdate = update;
    ds.config().entryPerturb = false;
    ds.load(md);
    Request req;
    req.exactWeightsAfter = after;
    return ds.solveFromBasis(LpBasis(), req);
  };
  DualSimplex approx, switched, late, exact, exactField;
  const Result ra = solve(2, kLpCountInf, approx);
  const LpCount at = ra.iterations / 3;
  const Result rs = solve(2, at, switched);
  const Result rl = solve(2, ra.iterations + 1, late);
  const Result re = solve(1, kLpCountInf, exact);
  const Result rf = solve(1, at, exactField);
  const std::string tag = "exact weights after " + std::to_string((long long)at);
  for (const Result* r : {&ra, &rs, &rl, &re, &rf})
    check(r->status == Status::kOptimal &&
              std::fabs(r->objective - full.objective) <= 1e-9 * std::max(1.0, std::fabs(full.objective)),
          tag + ": optimum " + statusName(r->status) + " " + fmt(r->objective));
  check(at > 0 && approx.counters().exactWeightSwitches == 0 && switched.counters().exactWeightSwitches == 1,
        tag + ": one switch, " + std::to_string((long long)switched.counters().exactWeightSwitches));
  check(late.counters().exactWeightSwitches == 0 && rl.iterations == ra.iterations &&
            statesEqual(late.state(), approx.state()),
        tag + ": a solve that ends before the count is the solve without it");
  check(exactField.counters().exactWeightSwitches == 0 && rf.iterations == re.iterations &&
            statesEqual(exactField.state(), exact.state()),
        tag + ": an engine with the exact update is not touched");
  DualSimplex::WeightAccuracy ws, wa;
  check(switched.weightAccuracy(false, ws) && approx.weightAccuracy(false, wa), tag + ": weights measured");
  check(ws.maxRatio <= 1 + 1e-6 && ws.minRatio >= 1 - 1e-6,
        tag + ": exact weights at the end, ratio " + fmt(ws.minRatio) + " .. " + fmt(ws.maxRatio));
  check(wa.maxRatio > 1 + 1e-6 || wa.minRatio < 1 - 1e-6, tag + ": the approximate update leaves other weights (vacuous)");
  // The next solve of the switched engine: the approximate update again.
  Edits edit;
  edit.cols.push_back({0, md.col_lower[0], md.col_lower[0]});
  const int64_t seeds = switched.counters().weightSeeds;
  const Result next = switched.solve(edit, Request());
  check(next.status != Status::kUnreliable && switched.counters().exactWeightSwitches == 1 &&
            switched.counters().weightSeeds == seeds,
        tag + ": the next solve does not switch");
  std::cout << "exact weights after: iterations approximate " << ra.iterations << ", switched at " << at << " "
            << rs.iterations << ", exact " << re.iterations << '\n';
}

// The engine's own iteration cap (lowered through the test hook) ends the
// solve as IterationLimit with internalCap and a valid basis, from which a
// continued solve, warm and cold, reaches the optimum; the request's limit
// at the same count is not marked.
void testIterationCap() {
  Result full;
  const LpModel md = longRandom(91, 30, 40, 30, &full);
  if (md.num_col == 0) return;
  for (LpCount cap : {LpCount(1), LpCount(7), full.iterations / 2}) {
    const std::string tag = "iteration cap " + std::to_string((long long)cap);
    DualSimplex ds;
    ds.load(md);
    ds.testIterationCap = cap;
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kIterationLimit && r.internalCap && r.iterations == cap,
          tag + ": status " + statusName(r.status) + " internal " + std::to_string(int(r.internalCap)) + " iterations " +
              std::to_string((long long)r.iterations));
    LpBasis b;
    ds.getBasis(b);
    check(ds.hasState() && b.valid, tag + ": valid basis");
    if (r.objectiveIsBound)
      check(r.objective <= full.objective + 1e-7 * (1 + std::fabs(full.objective)), tag + ": bound");
    ds.testIterationCap = -1;
    const Result c = ds.solve(Edits(), Request());
    check(c.status == Status::kOptimal &&
              std::fabs(c.objective - full.objective) <= 1e-9 * std::max(1.0, std::fabs(full.objective)),
          tag + ": continued " + statusName(c.status));
    DualSimplex again;
    again.load(md);
    const Result d = again.solveFromBasis(b, Request());
    check(d.status == Status::kOptimal &&
              std::fabs(d.objective - full.objective) <= 1e-9 * std::max(1.0, std::fabs(full.objective)),
          tag + ": cold from the capped basis " + statusName(d.status));
    // The request's own limit at the same count: not the engine's cap.
    DualSimplex own;
    own.load(md);
    Request lim;
    lim.iterationLimit = cap;
    const Result e = own.solveFromBasis(LpBasis(), lim);
    check(e.status == Status::kIterationLimit && !e.internalCap && e.iterations == cap, tag + ": request limit");
  }
  // Primal phase 2 (a cost-edit solve) under the cap: the same status.
  {
    DualSimplex ds;
    ds.load(md);
    const Result r0 = ds.solveFromBasis(LpBasis(), Request());
    check(r0.status == Status::kOptimal, "iteration cap primal: base solve");
    Edits e;
    for (int j = 0; j < md.num_col; ++j) e.costs.push_back({j, -md.col_cost[size_t(j)]});
    LpModel flipped = md;
    for (double& c : flipped.col_cost) c = -c;
    DualSimplex ref;
    ref.load(flipped);
    const Result rr = ref.solveFromBasis(LpBasis(), Request());
    ds.testIterationCap = 1;
    Request primal;
    primal.method = Method::kPrimal;
    const int64_t runs0 = ds.counters().primalRuns;
    const Result r = ds.solve(e, primal);
    std::cout << "iteration cap primal: status=" << statusName(r.status) << " internal=" << r.internalCap
              << " primal_runs=" << ds.counters().primalRuns - runs0 << '\n';
    check(ds.counters().primalRuns > runs0, "iteration cap primal: primal phase 2 ran");
    if (rr.status == Status::kOptimal && r.iterations > 0) {
      check(r.status == Status::kIterationLimit && r.internalCap,
            std::string("iteration cap primal: status ") + statusName(r.status));
      ds.testIterationCap = -1;
      const Result c = ds.solve(Edits(), Request());
      check(c.status == Status::kOptimal &&
                std::fabs(c.objective - rr.objective) <= 1e-9 * std::max(1.0, std::fabs(rr.objective)),
            std::string("iteration cap primal: continued ") + statusName(c.status));
    }
  }
}

// The recovery chain (Config::recoverDeclines), each step forced through the
// decline hook: a warm solve whose own attempt declines is answered by a
// fresh install of the basis it reached; when that restart declines too, by
// a fresh install of the basis the solve started from; when both decline,
// by a standalone solve from the start basis (which leaves the engine's
// configuration as it was); when that declines too the solve ends
// Unreliable with the first reason.  The answers match a solve without
// declines, every attempt's iterations are counted against the request's
// limit, a cold solve takes the first and the third step, the reasons
// outside the basis restarts take the third step only, and engines without
// the setting decline at once.
void testRecoveryChain() {
  Result full;
  const LpModel base = longRandom(123, 30, 40, 30, &full);
  if (base.num_col == 0) return;
  const int fresh = int(Recovery::kFreshBasis), entry = int(Recovery::kEntryBasis);
  const int standalone = int(Recovery::kStandalone);
  for (int sense = 0; sense < 2; ++sense) {
    const LpModel model = sense ? maximizeTwin(base) : base;
    const std::string senseTag = sense ? "recovery max" : "recovery min";
    // A bound edit after which the warm solve needs a few pivots.
    Edits edit;
    Result ref;
    {
      DualSimplex probe;
      probe.load(model);
      probe.solveFromBasis(LpBasis(), Request());
      std::vector<double> x;
      probe.getColValues(x);
      for (int j = 0; j < model.num_col && edit.cols.empty(); ++j) {
        const double lo = model.col_lower[size_t(j)];
        if (!(lo > -kLpInf) || !(x[size_t(j)] > lo + 1e-3)) continue;
        Edits e;
        e.cols.push_back({j, lo, lo + 0.5 * (x[size_t(j)] - lo)});
        DualSimplex a;
        a.load(model);
        a.solveFromBasis(LpBasis(), Request());
        const Result w = a.solve(e, Request());
        if (w.status == Status::kOptimal && w.iterations >= 4) {
          edit = e;
          ref = w;
        }
      }
    }
    check(!edit.cols.empty(), senseTag + ": an edit with a warm solve of several pivots");
    if (edit.cols.empty()) continue;
    auto same = [&](const Result& r) {
      return r.status == Status::kOptimal &&
             std::fabs(r.objective - ref.objective) <= 1e-9 * std::max(1.0, std::fabs(ref.objective));
    };
    struct Run {
      Result r;
      Counters c;
      int left;
    };
    auto warm = [&](DualSimplex& ds, bool recover, int attempts, Decline reason, LpCount after, const Request& req) {
      ds.config().recoverDeclines = recover;
      ds.load(model);
      ds.solveFromBasis(LpBasis(), Request());
      ds.resetCounters();
      ds.testDeclineAttempts = attempts;
      ds.testDeclineReason = reason;
      ds.testDeclineAfter = after;
      Run out;
      out.r = ds.solve(edit, req);
      out.c = ds.counters();
      out.left = ds.testDeclineAttempts;
      ds.testDeclineAttempts = 0;
      return out;
    };
    for (Decline reason : {Decline::kPivotRejected, Decline::kDualInfeasibleAfterShift, Decline::kStall}) {
      const int k = int(reason);
      const std::string tag = senseTag + " " + declineName(reason);
      for (LpCount after : {LpCount(0), LpCount(2)}) {
        const std::string at = tag + " after " + std::to_string((long long)after);
        {
          // Step 1: the basis the declined attempt reached.
          DualSimplex ds;
          const Run a = warm(ds, true, 1, reason, after, Request());
          check(same(a.r) && a.r.recovery == Recovery::kFreshBasis && a.r.recoveredFrom == reason && a.left == 0,
                at + ": fresh basis answers, " + statusName(a.r.status) + " " + recoveryName(a.r.recovery));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryAnswered[fresh][k] == 1 &&
                    a.c.recoveryTried[entry][k] == 0 && a.r.iterations >= after &&
                    a.c.recoveryIterations[fresh] == a.r.iterations - after,
                at + ": fresh basis counters");
          // The recovered state is an ordinary one: the next warm solve.
          const Result again = ds.solve(Edits(), Request());
          check(same(again) && again.recovery == Recovery::kNone, at + ": warm solve after the recovery");
        }
        {
          // Step 2: the basis the solve started from.
          DualSimplex ds;
          const Run a = warm(ds, true, 2, reason, after, Request());
          check(same(a.r) && a.r.recovery == Recovery::kEntryBasis && a.r.recoveredFrom == reason && a.left == 0,
                at + ": entry basis answers, " + statusName(a.r.status) + " " + recoveryName(a.r.recovery));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryAnswered[fresh][k] == 0 &&
                    a.c.recoveryTried[entry][k] == 1 && a.c.recoveryAnswered[entry][k] == 1 &&
                    a.r.iterations >= 2 * after,
                at + ": entry basis counters");
        }
        {
          // Step 3: the standalone solve from the entry basis.
          DualSimplex ds;
          const bool perturb = ds.config().entryPerturb;
          const Run a = warm(ds, true, 3, reason, after, Request());
          check(same(a.r) && a.r.recovery == Recovery::kStandalone && a.r.recoveredFrom == reason && a.left == 0,
                at + ": standalone solve answers, " + statusName(a.r.status) + " " + recoveryName(a.r.recovery));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryTried[entry][k] == 1 &&
                    a.c.recoveryAnswered[fresh][k] + a.c.recoveryAnswered[entry][k] == 0 &&
                    a.c.recoveryTried[standalone][k] == 1 && a.c.recoveryAnswered[standalone][k] == 1 &&
                    a.r.iterations >= 3 * after,
                at + ": standalone counters");
          check(!ds.config().standalone && ds.config().entryPerturb == perturb,
                at + ": configuration restored after the standalone solve");
          const Result again = ds.solve(Edits(), Request());
          check(same(again) && again.recovery == Recovery::kNone, at + ": warm solve after the standalone recovery");
        }
        {
          // Every step declines: Unreliable with the first reason; the
          // caller's cold start still solves the LP.
          DualSimplex ds;
          const Run a = warm(ds, true, 4, reason, after, Request());
          check(a.r.status == Status::kUnreliable && a.r.reason == reason && a.r.recovery == Recovery::kNone &&
                    a.left == 0 && a.r.iterations == 4 * after,
                at + ": declines after every step, " + statusName(a.r.status));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryTried[entry][k] == 1 &&
                    a.c.recoveryTried[standalone][k] == 1 &&
                    a.c.recoveryAnswered[fresh][k] + a.c.recoveryAnswered[entry][k] +
                            a.c.recoveryAnswered[standalone][k] ==
                        0 &&
                    !ds.hasState() && !ds.config().standalone,
                at + ": decline counters");
          const Result cold = ds.solveFromBasis(LpBasis(), Request());
          check(same(cold), at + ": cold solve after the decline");
        }
      }
      {
        // The restarts run on what the request's iteration limit has left.
        DualSimplex ds;
        Request lim;
        lim.iterationLimit = 3;
        const Run a = warm(ds, true, 1, reason, 2, lim);
        check((a.r.status == Status::kIterationLimit || same(a.r)) && a.r.iterations <= 3 &&
                  a.r.recovery == Recovery::kFreshBasis,
              tag + ": limit across the attempts, " + statusName(a.r.status) + " at " +
                  std::to_string((long long)a.r.iterations));
      }
      {
        // Without the setting the first decline is the result.
        DualSimplex ds;
        const Run a = warm(ds, false, 1, reason, 0, Request());
        check(a.r.status == Status::kUnreliable && a.r.reason == reason && a.c.recoveryTried[fresh][k] == 0,
              tag + ": no recovery without the setting");
      }
      {
        // A cold solve was installed afresh from its start basis already:
        // the first step, then the standalone solve from the given basis.
        DualSimplex ds;
        ds.config().recoverDeclines = true;
        ds.load(model);
        ds.testDeclineReason = reason;
        ds.testDeclineAttempts = 1;
        const Result one = ds.solveFromBasis(LpBasis(), Request());
        check(one.status == Status::kOptimal && one.recovery == Recovery::kFreshBasis &&
                  std::fabs(one.objective - (sense ? -full.objective : full.objective)) <=
                      1e-9 * std::max(1.0, std::fabs(full.objective)),
              tag + ": cold solve recovered, " + statusName(one.status));
        ds.testDeclineAttempts = 2;
        const Result two = ds.solveFromBasis(LpBasis(), Request());
        check(two.status == Status::kOptimal && two.recovery == Recovery::kStandalone &&
                  std::fabs(two.objective - (sense ? -full.objective : full.objective)) <=
                      1e-9 * std::max(1.0, std::fabs(full.objective)) &&
                  ds.testDeclineAttempts == 0 && ds.counters().recoveryTried[entry][k] == 0,
              tag + ": cold solve, standalone step, " + statusName(two.status));
        ds.testDeclineAttempts = 3;
        const Result three = ds.solveFromBasis(LpBasis(), Request());
        check(three.status == Status::kUnreliable && three.reason == reason && ds.testDeclineAttempts == 0 &&
                  ds.counters().recoveryTried[entry][k] == 0,
              tag + ": cold solve, no entry step");
      }
    }
    for (Decline reason : {Decline::kUnprovenInfeasible, Decline::kAccuracy, Decline::kDrift, Decline::kNoFactor}) {
      // Reasons outside the basis restarts: the standalone solve only.
      const int k = int(reason);
      DualSimplex ds;
      const Run a = warm(ds, true, 1, reason, 0, Request());
      check(same(a.r) && a.r.recovery == Recovery::kStandalone && a.r.recoveredFrom == reason && a.left == 0 &&
                a.c.recoveryTried[fresh][k] == 0 && a.c.recoveryTried[entry][k] == 0 &&
                a.c.recoveryAnswered[standalone][k] == 1,
            senseTag + " " + declineName(reason) + ": answered by the standalone solve");
      DualSimplex twice;
      const Run b = warm(twice, true, 2, reason, 0, Request());
      check(b.r.status == Status::kUnreliable && b.r.reason == reason && b.left == 0 &&
                b.c.recoveryTried[fresh][k] == 0 && b.c.recoveryTried[entry][k] == 0 &&
                b.c.recoveryTried[standalone][k] == 1 && b.c.recoveryAnswered[standalone][k] == 0,
            senseTag + " " + declineName(reason) + ": declines after the standalone solve");
    }
  }
}

// A slow-iteration LP (a few hundred rows, tens of thousands of dense
// columns: every PRICE and ratio test touches millions of entries) under a
// 0.1 s time limit returns TimeLimit with a valid basis, within a bounded
// overrun (the clock is read every 16 iterations).
void testTimeLimitOverrun() {
  const int m = 150, n = 20000;
  std::mt19937 rng(4242);
  std::uniform_real_distribution<double> U(0, 1);
  LpModel md;
  md.num_col = n;
  md.num_row = m;
  md.col_cost.resize(size_t(n));
  md.col_lower.assign(size_t(n), 0.0);
  md.col_upper.assign(size_t(n), 1.0);
  md.a_start.push_back(0);
  for (int j = 0; j < n; ++j) {
    md.col_cost[size_t(j)] = -(1 + std::floor(U(rng) * 100));
    for (int i = 0; i < m; ++i) {
      md.a_index.push_back(i);
      md.a_value.push_back(1 + std::floor(U(rng) * 50));
    }
    md.a_start.push_back(LpIndex(md.a_index.size()));
  }
  md.row_lower.assign(size_t(m), -inf);
  md.row_upper.resize(size_t(m));
  for (int i = 0; i < m; ++i) md.row_upper[size_t(i)] = 10 * n * (0.5 + U(rng));
  DualSimplex ds;
  std::string why;
  check(ds.load(md, &why), "time limit: load " + why);
  Request req;
  req.timeLimit = 0.1;
  const auto t0 = std::chrono::steady_clock::now();
  const Result r = ds.solveFromBasis(LpBasis(), req);
  const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  LpBasis b;
  ds.getBasis(b);
  std::cout << "time limit: status=" << statusName(r.status) << " iterations=" << r.iterations
            << " seconds=" << r.seconds << " wall=" << wall << '\n';
  check(r.status == Status::kTimeLimit, std::string("time limit: status ") + statusName(r.status));
  check(ds.hasState() && b.valid, "time limit: valid basis");
  check(r.iterations > 0 && wall < req.timeLimit + 0.5, "time limit: overrun bounded, wall " + fmt(wall));
}

Edits fullEditsWithCosts(const LpModel& md) {
  Edits full = fullEdits(md);
  full.colCost = md.col_cost.data();
  return full;
}

struct CostStats {
  int64_t primalEntries = 0, primalIterations = 0, dualIterations = 0, boundPerturbations = 0,
          primalFlips = 0, rebuilds = 0, cleanupRuns = 0, midRestores = 0, endRestores = 0;
};

void testCostEditSeed(uint32_t seed, int trials, RandomStats& st, CostStats& cs) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> U(0, 1);
  for (int trial = 0; trial < trials; ++trial) {
    const int m = 2 + int(U(rng) * 40), n = 2 + int(U(rng) * 60);
    const bool bad = trial % 3 == 2;
    RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, bad);
    LpModel md = R.md;
    DualSimplex ds;
    // BEERS_TEST_LP_FUZZ_LANE=1: the lambda-cleanup lane's configuration:
    // approximate DSE update (primal weights follow it), tolP 1e-9.
    static const bool lane = std::getenv("BEERS_TEST_LP_FUZZ_LANE") && std::atoi(std::getenv("BEERS_TEST_LP_FUZZ_LANE")) != 0;
    if (lane) {
      ds.config().weightUpdate = 2;
      ds.tolerances().primal = 1e-9;
    }
    if (!ds.load(md)) {
      check(false, "costedit load");
      continue;
    }
    // Knob coverage: pricing, weight update, bound perturbation, entry
    // perturbation of the dual path (the cleanup instance runs it off).
    ds.config().primalPricing = U(rng) < 0.8 ? 1 : 0;
    ds.config().primalExactWeights = U(rng) < 0.8;
    if (lane) ds.config().primalExactWeights = -1;
    ds.config().primalPerturb = U(rng) < 0.8;
    if (U(rng) < 0.3) ds.config().primalPerturbAfter = 0;
    ds.config().entryPerturb = U(rng) < 0.5;
    // Lane perturbation (the cleanup lane form on LPs with >= 1000
    // rows): the perturbation also on cold solves and with free structurals.
    if (lane && ds.config().entryPerturb) {
      ds.config().perturbColdSolves = true;
      ds.config().perturbFreeAbort = 0;
    }
    if (std::getenv("BEERS_TEST_LP_FULL_VERIFY")) ds.config().incrementalVerify = false;
    Request req;
    LpBasis none;
    const Result r0 = ds.solveFromBasis(none, req);
    const std::string tag = "costedit seed " + std::to_string(seed) + " trial " + std::to_string(trial) +
                            " m=" + std::to_string(m) + " n=" + std::to_string(n);
    checkResult(tag + " cold", md, ds, r0, referenceSolve(md), inf, st);
    if (r0.status != Status::kOptimal) continue;
    const LpModel md0 = md;
    Checkpoint cp0, cpMid;
    ds.checkpoint(cp0);
    LpModel mdMid;
    double midObjective = 0;
    bool haveMid = false;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    const Counters c0 = ds.counters();
    for (int round = 0; round < 8; ++round) {
      const std::string rtag = tag + " round " + std::to_string(round);
      // BEERS_TEST_LP_COST_CAPTURE=seed,trial,round,path: the round's start (model,
      // basis, knobs) and edits as a CostRegression initializer.
      bool capture = false;
      std::string capPath;
      LpModel capMd;
      LpBasis capBasis;
      if (const char* cap = std::getenv("BEERS_TEST_LP_COST_CAPTURE")) {
        unsigned cs0 = 0;
        int ct = -1, cr = -1;
        char buf[512] = {0};
        if (std::sscanf(cap, "%u,%d,%d,%511s", &cs0, &ct, &cr, buf) == 4 && cs0 == seed && ct == trial &&
            cr == round) {
          capture = true;
          capPath = buf;
          capMd = md;
          ds.getBasis(capBasis);
        }
      }
      Edits ed;
      ed.costs = randomCostEdits(rng, md, md0.col_cost, U(rng) < 0.1);
      if (U(rng) < 0.35) {
        Edits be = randomEdits(rng, md, ds, cl0, cu0);
        ed.cols = be.cols;
        ed.rows = be.rows;
      }
      Request q;
      const double mk = U(rng);
      q.method = mk < 0.7 ? Method::kAuto : mk < 0.85 ? Method::kDual : Method::kPrimal;
      const Reference ref = referenceSolve(md);
      if (capture) {
        FILE* f = std::fopen(capPath.c_str(), "w");
        if (f) {
          auto vec = [&](const char* name, const std::vector<double>& v) {
            std::fprintf(f, "  /*%s*/ {", name);
            for (size_t k = 0; k < v.size(); ++k) std::fprintf(f, "%s%.17g", k ? ", " : "", v[k]);
            std::fprintf(f, "},\n");
          };
          auto ivec = [&](const char* name, const auto& v) {
            std::fprintf(f, "  /*%s*/ {", name);
            for (size_t k = 0; k < v.size(); ++k) std::fprintf(f, "%s%d", k ? ", " : "", int(v[k]));
            std::fprintf(f, "},\n");
          };
          std::fprintf(f, "{\"%s\", %d, %d, %d, %d, %d, %d, %d, %.17g,\n", rtag.c_str(), ds.config().primalPricing,
                       int(ds.config().primalExactWeights), int(ds.config().primalPerturb), ds.config().primalPerturbAfter, int(ds.config().entryPerturb),
                       int(q.method), capMd.num_row, capMd.offset);
          vec("cost", capMd.col_cost);
          vec("col_lower", capMd.col_lower);
          vec("col_upper", capMd.col_upper);
          vec("row_lower", capMd.row_lower);
          vec("row_upper", capMd.row_upper);
          ivec("a_start", capMd.a_start);
          ivec("a_index", capMd.a_index);
          vec("a_value", capMd.a_value);
          ivec("col_status", capBasis.col_status);
          ivec("row_status", capBasis.row_status);
          std::fprintf(f, "  /*cost edits*/ {");
          for (size_t k = 0; k < ed.costs.size(); ++k)
            std::fprintf(f, "%s{%d, %.17g}", k ? ", " : "", int(ed.costs[k].index), ed.costs[k].cost);
          std::fprintf(f, "},\n  /*col edits*/ {");
          for (size_t k = 0; k < ed.cols.size(); ++k)
            std::fprintf(f, "%s{%d, %.17g, %.17g}", k ? ", " : "", int(ed.cols[k].index), ed.cols[k].lower,
                         ed.cols[k].upper);
          std::fprintf(f, "},\n  /*row edits*/ {");
          for (size_t k = 0; k < ed.rows.size(); ++k)
            std::fprintf(f, "%s{%d, %.17g, %.17g}", k ? ", " : "", int(ed.rows[k].index), ed.rows[k].lower,
                         ed.rows[k].upper);
          std::fprintf(f, "}},\n");
          std::fclose(f);
        }
      }
      Result wr;
      if (U(rng) < 0.15) {
        Request lq = q;
        lq.iterationLimit = 1 + int(U(rng) * 5);
        wr = ds.solve(ed, lq);
        if (wr.status == Status::kIterationLimit) {
          ++st.limits;
          if (wr.objectiveIsBound) {
            ++st.limitBounds;
            const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
            check(L >= wr.objective - 1e-9 * (1 + std::fabs(wr.objective)),
                  rtag + " limit bound " + fmt(wr.objective) + " independent L " + fmt(L));
            if (ref.status == HighsModelStatus::kOptimal)
              check(wr.objective <= ref.objective + 1e-7 * (1 + std::fabs(ref.objective)),
                    rtag + " limit bound " + fmt(wr.objective) + " above native " + fmt(ref.objective));
          }
          Edits none2;
          wr = ds.solve(none2, q);
        }
      } else {
        wr = ds.solve(ed, q);
      }
      checkResult(rtag, md, ds, wr, ref, inf, st);
      if (wr.status == Status::kUnreliable) break;  // state invalid
      {
        // Every round's checkpoint (incremental bound / cost lists
        // after cost and bound edits) expands to the live state.
        Checkpoint cpRound;
        ds.checkpoint(cpRound);
        check(statesEqual(ds.state(), expanded(ds, cpRound)), rtag + " checkpoint round trip");
      }
      if (!haveMid && wr.status == Status::kOptimal && round >= 2) {
        ds.checkpoint(cpMid);
        check(statesEqual(ds.state(), expanded(ds, cpMid)), rtag + " lean checkpoint round trip (edited costs)");
        mdMid = md;
        midObjective = wr.objective;
        haveMid = true;
      }
    }
    const Counters& c1 = ds.counters();
    cs.primalEntries += c1.primalEntries - c0.primalEntries;
    cs.primalIterations += c1.primalPhase2Iterations - c0.primalPhase2Iterations;
    cs.dualIterations += c1.iterations - c0.iterations;
    cs.boundPerturbations += c1.boundPerturbations - c0.boundPerturbations;
    cs.primalFlips += c1.primalFlips - c0.primalFlips;
    cs.rebuilds += c1.primalRebuilds - c0.primalRebuilds;
    cs.cleanupRuns += c1.primalRuns - c0.primalRuns - (c1.primalEntries - c0.primalEntries);
    if (haveMid) {
      // The checkpoint carries its costs: restored bitwise, the next solve at
      // its bounds and costs is a zero-pivot Optimal at its objective.
      check(ds.activate(cpMid), tag + " mid activate");
      check(statesEqual(ds.state(), expanded(ds, cpMid)), tag + " mid restore: state differs from checkpoint");
      check(ds.checkEligible(), tag + " mid restore: eligible partition");
      const Result rm = ds.solve(fullEditsWithCosts(mdMid), req);
      check(rm.status == Status::kOptimal && rm.zeroPivot &&
                std::fabs(rm.objective - midObjective) <= 1e-9 * std::max(1.0, std::fabs(midObjective)),
            tag + " mid restore re-solve " + statusName(rm.status) + " " + fmt(rm.objective) + " vs " +
                fmt(midObjective));
      ++cs.midRestores;
      // From the restored state, the full diff back to the original costs and
      // bounds (primal phase 2 when it stays primal feasible) must reach the
      // original optimum.
      Request pq;
      pq.method = U(rng) < 0.5 ? Method::kPrimal : Method::kAuto;
      const Result rb = ds.solve(fullEditsWithCosts(md0), pq);
      checkResult(tag + " back to the original costs", md0, ds, rb, referenceSolve(md0), inf, st);
    }
    // Restore of the cold optimum (original costs) and its zero-pivot re-solve.
    check(ds.activate(cp0), tag + " activate");
    check(statesEqual(ds.state(), expanded(ds, cp0)), tag + " restored state equals checkpoint");
    check(ds.checkEligible(), tag + " restored eligible partition");
    const Result rr = ds.solve(fullEditsWithCosts(md0), req);
    check(rr.status == Status::kOptimal && rr.zeroPivot &&
              std::fabs(rr.objective - r0.objective) <= 1e-9 * std::max(1.0, std::fabs(r0.objective)),
          tag + " restore re-solve " + statusName(rr.status) + " " + fmt(rr.objective) + " vs " +
              fmt(r0.objective));
    ++cs.endRestores;
  }
}

// Hand cases: an edit that makes the LP unbounded (Unbounded with a
// verified ray from the primal path), its reversal (back to the optimum),
// and a cold solve with costs passed raw.
void testCostEditHand() {
  // min x0 + x1 s.t. x0 - x1 <= 1, x0 - 2 x1 <= 4, x >= 0.
  Dense A{2, 2, {1, -1, 1, -2}};
  LpModel md = toModel(A, {1, 1}, {0, 0}, {inf, inf}, {-inf, -inf}, {1, 4});
  DualSimplex ds;
  ds.config().entryPerturb = false;
  check(ds.load(md), "costedit-hand load");
  Request req;
  LpBasis none;
  Result r = ds.solveFromBasis(none, req);
  check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-12, "costedit-hand cold optimum 0");
  // c = (-1, -1): x0 = 1 + t, x1 = t is feasible for every t >= 0: unbounded.
  Edits ed;
  ed.costs = {{0, -1.0}, {1, -1.0}};
  r = ds.solve(ed, req);
  check(r.status == Status::kUnbounded, std::string("costedit-hand unbounded: ") + statusName(r.status) +
                                               " " + declineName(r.reason));
  // Unbounded leaves a valid (primal feasible) state: back to c = (1, 1).
  ed.costs = {{0, 1.0}, {1, 1.0}};
  r = ds.solve(ed, req);
  check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-9,
        std::string("costedit-hand back to the optimum: ") + statusName(r.status) + " " + fmt(r.objective));
  // c = (-1, 3): x0 <= 1 + x1 gives -x0 + 3 x1 >= -1 + 2 x1: optimum -1 at (1, 0).
  ed.costs = {{0, -1.0}, {1, 3.0}};
  md.col_cost = {-1.0, 3.0};
  r = ds.solve(ed, req);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 1) <= 1e-9,
        std::string("costedit-hand primal phase 2: ") + statusName(r.status) + " " + fmt(r.objective));
  check(ds.counters().primalEntries >= 1, "costedit-hand: primal phase 2 not entered");
  // Cold solve with raw costs (the pending-engine path).
  DualSimplex cold;
  cold.config().entryPerturb = false;
  LpModel md1 = md;
  md1.col_cost = {1.0, 1.0};
  check(cold.load(md1), "costedit-hand cold load");
  Edits raw;
  raw.costs = {{0, -1.0}, {1, 3.0}};
  r = cold.solveFromBasis(none, req, WeightMode::kExactIfSmall, &raw);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 1) <= 1e-9,
        std::string("costedit-hand raw costs: ") + statusName(r.status) + " " + fmt(r.objective));
  std::cout << "costedit-hand: ok\n";
}


// Zero-cost recession rays.  min x2 s.t. x0 - x1 = 0, x0 + x2 >= 1,
// x0, x1 >= 0 unbounded above, 0 <= x2 <= 10.  x0 = x1 = t grows without
// bound at cost c0 t.  A cost edit c0 = -5e-9 (-0.05 tolD) leaves an
// unboxed wrong sign beyond the 0.01 tolD cleanup threshold whose primal
// direction is unblocked but improves by less than the dual tolerance: the
// lambda-cleanup lane on enigma hit exactly this (zero-cost lambda rays,
// d_q noise of y ~ 1e7) and declined (unproven_unbounded /
// dual_infeasible_after_shift).  Certified as a zero-cost ray it is
// exempted: Optimal.  Without the exemption: the decline.  A real
// improvement (c0 = -1e-3) stays Unbounded.
void testZeroCostRay() {
  Dense A{2, 3, {1, -1, 0, 1, 0, 1}};
  const LpModel md = toModel(A, {0, 0, 1}, {0, 0, 0}, {inf, inf, 10}, {0, 1}, {0, inf});
  for (int on : {1, 0}) {
    for (int method : {0, 2}) {
      DualSimplex ds;
      ds.config().entryPerturb = false;
      ds.config().rayExemptOn = on != 0;
      const std::string tag = std::string("zero-cost ray exempt=") + std::to_string(on) + " method=" +
                              std::to_string(method);
      check(ds.load(md), tag + " load");
      Request req;
      LpBasis none;
      Result r = ds.solveFromBasis(none, req);
      check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-12, tag + " cold optimum 0");
      Edits ed;
      ed.costs = {{0, -5e-9}};
      req.method = method == 0 ? Method::kAuto : Method::kPrimal;
      r = ds.solve(ed, req);
      if (on) {
        check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-6,
              tag + " tiny improvement: " + statusName(r.status) + " " + declineName(r.reason) + " " +
                  fmt(r.objective));
        check(ds.counters().rayExempts >= 1, tag + " no exemption counted");
      } else {
        check(r.status != Status::kOptimal || ds.counters().rayExempts == 0, tag + " exemption while off");
        check(r.status != Status::kUnbounded, tag + " tiny improvement claimed Unbounded");
      }
      // A real improvement along the same ray stays Unbounded.
      DualSimplex ub;
      ub.config().entryPerturb = false;
      ub.config().rayExemptOn = on != 0;
      check(ub.load(md), tag + " load 2");
      req.method = Method::kAuto;
      r = ub.solveFromBasis(none, req);
      ed.costs = {{0, -1e-3}};
      req.method = method == 0 ? Method::kAuto : Method::kPrimal;
      r = ub.solve(ed, req);
      check(r.status == Status::kUnbounded,
            tag + " real improvement: " + statusName(r.status) + " " + declineName(r.reason));
    }
  }
  std::cout << "zero-cost-ray: ok\n";
}

// Regressions of the long cost-edit fuzz (BEERS_TEST_LP_FUZZ=1): seed 1 trial 1745
// round 5 and seed 4 trial 1082 round 7, captured with
// BEERS_TEST_LP_COST_CAPTURE=seed,trial,round,path (round start: model, basis,
// knobs; then the round's edits).  Both ended Optimal, KKT-clean at 1e-7,
// but 3.5e-6 / 2.8e-5 relative ABOVE the optimum: a ranged row at a bound
// whose dual was wrong-signed within tolD (row 13 y = 2.1e-8, range 3.2e4;
// row 7 y = -3.3e-8, range 4.9e4).  Primal phase 2 prices boxed variables at
// tolD and the verification hands only structurals to the flip cleanup, so
// nothing flipped the logical.  Fixed by the Optimal-exit boxed scan
// (every Optimal exit since the PR #49 review fixes; before them, modes 0
// and 1 were both checked here and the scan-off mode was printed for
// information).
struct CostRegression {
  const char* name;
  int primalPricing, primalExactWeights, primalPerturb, primalPerturbAfter, entryPerturb, method, m;
  double offset;
  std::vector<double> cost, colLower, colUpper, rowLower, rowUpper;
  std::vector<int> aStart, aIndex;
  std::vector<double> aValue;
  std::vector<int> colStatus, rowStatus;
  std::vector<CostEdit> costs;
  std::vector<BoundEdit> cols, rows;
};

const std::vector<CostRegression>& costRegressions() {
  static const std::vector<CostRegression> cases = {
{"costedit seed 1 trial 1745 m=40 n=34 round 5", 1, 1, 1, 3, 1, 2, 40, 6.8985314569907707,
  /*cost*/ {-0, 0, -100, -20, -0.002, -0.70000000000000007, 0, 0, 1000, -1.1000000000000001, -100, 3.6000000000000001, 0.0030000000000000001, 5000, 0.059999999999999998, 0.040000000000000001, 6, 0, 700, -8000, 0.060000000000000005, 0, -5000, 600, -3000, 0.40000000000000002, 0.40000000000000002, -5, 0, -0, 0, 0.10000000000000001, -300, 0},
  /*col_lower*/ {0, 0, -inf, 0.20000000000000001, -inf, 0, 0, -inf, 0, -inf, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -inf, 0, 0, 0, 0, 0, 1, 0, 1, -inf, 0, 0.02, -inf},
  /*col_upper*/ {2000, 0.002, 0.5, 0.20000000000000001, 5000, 20, 100, inf, inf, 50, 0.01, 1, 2000, 0.002, 500, 500, inf, 0.30000000000000004, 0.040000000000000001, 0.002, inf, inf, 0.0050000000000000001, 0.01, 0.0030000000000000001, 20, 10, 1, 0.01, 1, 0.0050000000000000001, 30, 0.02, inf},
  /*row_lower*/ {-190.24700361674306, 0.002429445378900265, -inf, -inf, 5077.9443865637813, -inf, -inf, 0.0073329355441007806, 0.009945287428720492, -inf, -inf, -0.0090198657719383138, -9086.1963377171669, 475693.39360761148, -16.458995434236279, -0.0035033230661966801, -inf, -1.1689860243983923, -24251.814078960662, 0.34059592125861132, 0.013844891314576094, -242401.89250139054, -1.2216956091887436, -4064.7222677023578, -inf, -0.32502766394420746, -0.00088097358061405375, -inf, -inf, 3.2974153256571048, 0.0036844337621729263, -0.0056023362936045455, -inf, -inf, -inf, -inf, -inf, -inf, -inf, 2404.5289458078178},
  /*row_upper*/ {-190.24700361674306, inf, -266.99456646064772, -0.015319093975197803, 12033.278635507111, -56.879764477245637, 10420.306086727374, 0.0073329355441007806, inf, -0.76476126858416871, -0.78282416858858439, inf, -1225.1734759060682, 507446.83977353718, inf, -0.0035033230661966801, 0.44427703771641958, -1.1689860243983923, inf, 0.34059592125861132, 0.01590166999100668, -242401.89250139054, inf, inf, -61.21981352430938, inf, -0.00057077037924063777, 152931.02432097017, -0.18566409199453571, 5.5551855525178988, inf, -0.0056023362936045455, 0.010734618454735136, 3.3383350130393774, -143618.42567177428, 1.6640796437437428, -0.0012500369772148422, -63334.128224877903, -0.13316175742907624, 2404.5289458078178},
  /*a_start*/ {0, 14, 24, 35, 46, 56, 71, 93, 104, 117, 130, 142, 153, 168, 176, 193, 206, 218, 232, 241, 253, 260, 277, 285, 295, 303, 319, 333, 341, 351, 363, 375, 386, 396, 410},
  /*a_index*/ {1, 2, 3, 4, 5, 6, 11, 19, 23, 25, 26, 33, 34, 37, 1, 6, 13, 21, 24, 28, 29, 30, 32, 33, 2, 5, 7, 8, 11, 13, 16, 18, 24, 30, 37, 1, 7, 8, 9, 12, 13, 21, 24, 25, 34, 38, 0, 2, 6, 10, 20, 22, 23, 29, 34, 38, 1, 3, 4, 5, 8, 12, 13, 14, 18, 21, 22, 23, 29, 33, 37, 0, 1, 4, 5, 6, 7, 8, 10, 12, 13, 15, 19, 23, 26, 28, 31, 32, 33, 34, 35, 38, 39, 0, 1, 5, 12, 13, 15, 17, 25, 32, 36, 38, 1, 2, 5, 12, 16, 17, 18, 23, 25, 29, 30, 35, 38, 5, 8, 9, 16, 18, 21, 24, 27, 29, 30, 34, 36, 37, 1, 2, 4, 16, 17, 18, 24, 25, 31, 32, 36, 39, 3, 4, 5, 9, 14, 15, 20, 22, 24, 34, 37, 6, 7, 10, 12, 14, 18, 19, 22, 23, 24, 29, 34, 37, 38, 39, 0, 5, 10, 11, 19, 20, 29, 35, 4, 10, 11, 12, 13, 20, 21, 22, 24, 25, 27, 28, 32, 34, 35, 37, 39, 6, 10, 13, 19, 23, 24, 29, 30, 31, 32, 34, 38, 39, 2, 3, 5, 10, 13, 23, 26, 31, 33, 36, 37, 38, 5, 10, 13, 14, 15, 19, 22, 23, 24, 31, 33, 35, 38, 39, 7, 10, 12, 22, 23, 26, 27, 37, 38, 3, 4, 6, 7, 10, 14, 18, 20, 23, 24, 25, 32, 2, 3, 12, 25, 27, 28, 31, 2, 8, 10, 13, 16, 17, 18, 20, 21, 24, 25, 26, 28, 31, 32, 35, 38, 2, 4, 6, 14, 17, 29, 35, 39, 2, 3, 5, 14, 23, 24, 29, 35, 38, 39, 11, 13, 23, 24, 33, 34, 36, 39, 1, 3, 5, 9, 10, 16, 17, 19, 20, 21, 25, 29, 30, 33, 34, 37, 0, 1, 6, 7, 9, 13, 16, 23, 29, 33, 35, 37, 38, 39, 5, 7, 9, 15, 18, 26, 32, 37, 0, 3, 13, 14, 15, 16, 18, 23, 35, 36, 2, 6, 7, 10, 12, 20, 23, 28, 32, 35, 36, 39, 2, 5, 8, 11, 12, 15, 18, 23, 26, 32, 34, 36, 0, 1, 9, 10, 14, 21, 23, 26, 33, 34, 36, 7, 8, 12, 17, 20, 23, 26, 27, 30, 34, 3, 9, 10, 15, 21, 22, 23, 25, 27, 28, 33, 35, 36, 38},
  /*a_value*/ {1.9999999999999999e-06, -0.040000000000000001, 1.0000000000000001e-05, 4, -0.0050000000000000001, -9, 1.0000000000000001e-05, 8.9999999999999992e-05, 0.40000000000000002, -8.0000000000000007e-05, -9.9999999999999995e-07, -0.00030000000000000003, -50, -3, -8, 1000000, 20000000, -60000000, -5000, -80, -6000, 3, 10, 600.00000000000011, 500, -20, -0.059999999999999998, -0.040000000000000001, -0.029999999999999999, 800000, -0.29999999999999999, 10000, 70, -0.01, -60000, 0.070000000000000007, 0.040000000000000001, -0.02, -70, -70000, 200000, -300000, -80, -0.5, 100000, -0.20000000000000001, -0.080000000000000002, -0.070000000000000007, -1, -6.0000000000000002e-05, 6.9999999999999999e-06, -0.00080000000000000004, -0.70000000000000007, -0.0070000000000000001, -70, -4.0000000000000003e-05, -0.00050000000000000001, 0.0060000000000000001, -200, -0.20000000000000001, -0.0007000000000000001, -900, -2000, 0.30000000000000004, -500, -9000, 0.090000000000000011, -20, -0.30000000000000004, -0.090000000000000011, -300, -0.20000000000000001, -5.0000000000000002e-05, -50, -0.070000000000000007, -20, 4.0000000000000003e-05, 6.0000000000000002e-05, 0.0001, 80, -500, -6.0000000000000002e-05, 0.0001, -2, -2.0000000000000003e-06, 0.00080000000000000004, -5.0000000000000004e-06, 0.00050000000000000001, 0.0040000000000000001, -100, -0.0050000000000000001, 0.0007000000000000001, -5, -10, 0.0030000000000000001, 5, -10000, 70000, -0.0030000000000000001, -0.60000000000000009, -0.059999999999999998, -0.059999999999999998, 0.00090000000000000008, 0.059999999999999998, 1, -4000, -500, -700000, 7.0000000000000009, 70, -900000, -90000, 5, 800, -0.40000000000000002, 80, -9, -0.80000000000000004, -0.00060000000000000006, -0.70000000000000007, 0.0080000000000000002, -600, -3000, -0.60000000000000009, 3000, 0.60000000000000009, -0.00040000000000000002, -1000, -8.0000000000000007e-05, -400, 0.90000000000000013, -3000, 200000, 9, -80, -400000, 800, -8, -0.090000000000000011, 9, 0.040000000000000001, -60000, 0.029999999999999999, -3000, -9, 8, -6, -0.0040000000000000001, -0.0080000000000000002, -0.70000000000000007, -7, 80000, -3000, 9, -6.0000000000000002e-06, -8.9999999999999992e-05, 8, 0.0070000000000000001, 3, -1.0000000000000001e-05, -0.00080000000000000004, -0.90000000000000002, 0.0090000000000000011, -0.002, 50, -5, -3.0000000000000001e-05, 0.59999999999999998, -90000, -1000, -50, 7, -40, -2, 1000, 100, -40, -0.00059999999999999995, 3.0000000000000001e-05, -100, -500, 2.0000000000000002e-05, 500, 0.006000000000000001, -0.029999999999999999, -0.00080000000000000004, 500, -0.001, -0.00040000000000000002, -100, -0.0030000000000000005, -100, -4, 60, -0.0001, 800, 0.001, 4, -0.040000000000000001, 0.080000000000000002, 6.0000000000000002e-05, -3.0000000000000005e-06, -0.00059999999999999995, 600, 0.00050000000000000001, 9, -70, -0.02, -1, -0.01, 10000, 400, -0.00069999999999999999, -0.00090000000000000008, -0.70000000000000007, 0.00040000000000000002, -1000, 0.080000000000000002, -70, -0.59999999999999998, 700000, -50, 0.02, 0.80000000000000004, 1, 3000, -30, -0.0090000000000000011, -1, 2, -0.70000000000000007, -1000, 0.29999999999999999, -4, -600000, 70, -70000, 0.069999999999999993, -5000000, -900000, -3, 10, 8000000, 3000000, -1, 40, 3000, -4000000, 2, 200000, -10000, -40, -80, -0.10000000000000001, 0.0007000000000000001, -10, 0.00050000000000000001, -100, -0.0007000000000000001, 5.0000000000000004e-06, -40000, 8, -80, -90000000, 10, -1000, 2000000, 3, -80000000, -5000, -50, -0.40000000000000002, -30, -0.5, -70, -700.00000000000011, 100, -40000, 3000000, 10000000, 5000, -300.00000000000006, 6000, -100, -200000, 9000, -5, 600, -500, -60000, -100, 1000, 40, -7.0000000000000009, 60000, -6, 10000000, 800000, -6000, 400, -70000000, 0.10000000000000001, 400000, -0.00090000000000000019, -0.0030000000000000001, 0.10000000000000001, 0.80000000000000004, -0.0089999999999999993, 0.0060000000000000001, -0.030000000000000006, -0.0089999999999999993, -0.0007000000000000001, 8000, 0.001, -0.30000000000000004, 0.00020000000000000001, 0.010000000000000002, -4000, -300, -3, 0.00020000000000000001, -400, -0.00060000000000000006, 0.30000000000000004, 9000, 0.001, -60, -0.80000000000000004, 0.060000000000000012, 0.020000000000000004, 800, 0.0080000000000000002, -70, 4, 0.001, 2, 0.001, 9000, 0.00060000000000000006, 0.029999999999999999, -1000, 10000, -6, 6000000, -900, 0.70000000000000007, -5, -200000, 20000, 10, 0.050000000000000003, 100, -6000, -0.0070000000000000001, 0.059999999999999998, 1000, 0.0050000000000000001, 300, -0.02, -0.040000000000000001, 0.70000000000000007, 0.00050000000000000001, 500, -70000, 3000, 9.0000000000000018, -8, 6000000, -1, -4000000, -500000, 0.40000000000000002, 100, 20000000, -0.69999999999999996, 7, 0.00060000000000000006, -0.90000000000000002, -0.007000000000000001, 0.10000000000000001, -5000, 40, -1.0000000000000001e-05, 0.060000000000000012, 4000, 9.0000000000000019e-05, 1, 0.29999999999999999, 500000, 70, 0.5, -40000, -0.030000000000000002, 9000000, 0.10000000000000001, 4000000, 0.0030000000000000001, 0.30000000000000004, 0.010000000000000002, -0.00040000000000000002, 1000, 0.030000000000000006, -20, 0.0089999999999999993, -1000, 0.001, 0.050000000000000003, 0.020000000000000004, -8.0000000000000007e-05, 0.0060000000000000001},
  /*col_status*/ {2, 1, 1, 0, 1, 1, 1, 1, 1, 1, 2, 2, 1, 1, 1, 1, 1, 2, 1, 1, 0, 1, 1, 1, 2, 2, 0, 0, 1, 0, 1, 1, 0, 1},
  /*row_status*/ {0, 0, 2, 1, 2, 1, 1, 0, 0, 1, 2, 0, 2, 2, 1, 0, 1, 0, 1, 0, 2, 0, 1, 1, 1, 0, 2, 1, 2, 2, 1, 0, 1, 1, 1, 1, 1, 1, 2, 0},
  /*cost edits*/ {{30, 0}, {23, 600}, {18, 490}, {10, -20}},
  /*col edits*/ {},
  /*row edits*/ {}},
{"costedit seed 4 trial 1082 m=15 n=42 round 7", 1, 1, 1, 0, 0, 0, 15, 9.2235690204034135,
  /*cost*/ {0, -0.0018000000000000004, -0.10000000000000001, 0.30000000000000004, 0.10000000000000001, -6, 0, 10, 0, 90, 9000, 0, 0, -0.80000000000000004, 50, -4, -0.0070000000000000001, 0, 6, 3000, 0, 0, 90, -0.050000000000000003, -0, 0, 0.60000000000000009, 0, -0.0060000000000000001, 0, 0, 0, 50, -700, -0.10000000000000001, 0, 0.050000000000000003, 7, 0.0090000000000000011, 0, -0.10000000000000001, 0},
  /*col_lower*/ {0, 922, 0, 0, 0, 0, 0, 0, 0, 0.30000000000000004, 0, 0, 0, 0, 0, 2, 0, -inf, 0, 0, -inf, 0, 0, 100, 0, -inf, 0, -inf, 0, -inf, -inf, -inf, 0, -inf, 0, -inf, 0, 0, 1711, 0, 0, 0},
  /*col_upper*/ {0.002, 4000, 0, 30, 200, 5, 4, 0.40000000000000002, 0.10000000000000001, 0.30000000000000004, inf, 50, 500, 0, 0, 2, 1000, 0.5, inf, 0, inf, 2, inf, 100, 0, 5000, 20, inf, 3000, inf, inf, inf, inf, 0.050000000000000003, 40, inf, 0, 4, 2000, 3000, 10, 0.30000000000000004},
  /*row_lower*/ {-inf, -159680.5189752607, 0.00035509866856375843, 113.71974827129257, -inf, -inf, 0.56233141249639762, -804993.96778220637, -319.91068221886815, -0.0019843476357397096, -inf, -0.45182262079953256, -inf, -inf, -3207.8569602921411},
  /*row_upper*/ {-63670.328738177894, -159680.5189752607, 0.00035509866856375843, 147.7497286290822, 46568.567075126368, 45736.779221803146, 0.56233141249639762, -756194.27290418511, -283.16429234145028, -0.0019843476357397096, 0.0048581875335063623, inf, 12455.926681791776, 1.7325186005887858, inf},
  /*a_start*/ {0, 3, 8, 10, 15, 18, 22, 27, 31, 35, 39, 44, 50, 53, 55, 59, 60, 63, 66, 71, 73, 78, 82, 85, 91, 95, 101, 104, 108, 112, 116, 119, 121, 125, 128, 131, 135, 140, 143, 148, 153, 155, 157},
  /*a_index*/ {5, 6, 9, 0, 1, 4, 6, 8, 1, 4, 0, 2, 3, 5, 8, 0, 4, 11, 3, 4, 6, 10, 1, 3, 8, 10, 11, 1, 4, 5, 13, 3, 5, 6, 14, 7, 8, 10, 14, 0, 1, 3, 12, 14, 3, 4, 8, 9, 11, 13, 3, 5, 9, 8, 13, 3, 4, 6, 7, 4, 1, 4, 7, 4, 5, 8, 4, 5, 6, 8, 11, 4, 8, 3, 5, 6, 9, 12, 3, 4, 5, 7, 2, 4, 11, 0, 1, 2, 3, 9, 13, 2, 7, 8, 13, 0, 3, 7, 10, 11, 13, 4, 10, 13, 6, 7, 11, 13, 1, 5, 6, 7, 0, 1, 6, 7, 6, 8, 11, 8, 11, 3, 6, 11, 13, 1, 2, 7, 3, 13, 14, 0, 3, 9, 11, 1, 4, 7, 11, 12, 8, 13, 14, 0, 2, 3, 10, 14, 2, 3, 6, 8, 10, 3, 8, 1, 12},
  /*a_value*/ {4000000, -40, 0.60000000000000009, -10, -60, -9, -8.9999999999999992e-05, 0.029999999999999999, 3000, 500, 600, 7.0000000000000007e-05, 5, 300, -3, -50, 20, -0.00089999999999999998, -50, -9000, -0.080000000000000002, -0.0060000000000000001, -40000, 90, 90, 0.0090000000000000011, 0.029999999999999999, -500000, 30000, -30000, -9, 400, 90000, 0.89999999999999991, -5000, 900000, 100, -0.070000000000000007, -6000, -4000000, -10000000, 90000, -1000000, -900000, 3, -700, -5, 2.0000000000000002e-05, -0.010000000000000002, 0.010000000000000002, -0.20000000000000001, 30, -9.0000000000000002e-06, 4, 0.070000000000000007, 600, 90000, 0.80000000000000004, -1000000, 3000, -50, -2, -10, 30000, 50000, -400, 6000, 4000, 0.040000000000000001, -70, 0.050000000000000003, 5000000, -60000, 3000, -400000, -1, -0.069999999999999993, 200000, -30, 6000, 8000, -60000, 0.002, 20000, 0.89999999999999991, -70, -200, -1.0000000000000002e-06, 0.90000000000000002, -6.000000000000001e-06, 0.001, -0.0030000000000000001, -800000, -500, 3.0000000000000004, 3, -0.02, -40, -3.9999999999999998e-06, 8.0000000000000007e-05, 0.00040000000000000002, -600, 0.00040000000000000002, 0.080000000000000016, -40, -30000000, 20, 600.00000000000011, 50, 5, 3.0000000000000001e-05, -70, -8000, 20000, 0.050000000000000003, -90000, 0.0089999999999999993, 1, -0.0030000000000000001, 400, -0.70000000000000007, -800, 0.89999999999999991, -0.10000000000000001, 3.0000000000000004, -8000000, -0.050000000000000003, 9000000, -5, -0.040000000000000008, -70, -90000, 100, -0.0050000000000000001, -0.70000000000000007, 400, 40, -500, -0.001, 80, 20, -0.20000000000000001, -500, -9, 4.9999999999999998e-07, -0.059999999999999998, -9.9999999999999995e-07, 0.40000000000000002, -4.9999999999999998e-07, -0.070000000000000007, -5.0000000000000002e-05, 0.089999999999999997, -3.9999999999999998e-06, 10, -6, 900000, 20000},
  /*col_status*/ {0, 2, 0, 1, 0, 2, 2, 0, 0, 0, 0, 1, 2, 0, 0, 0, 2, 1, 0, 0, 1, 0, 0, 0, 0, 2, 0, 1, 2, 1, 1, 1, 0, 2, 1, 1, 0, 0, 0, 0, 2, 2},
  /*row_status*/ {2, 0, 0, 0, 1, 2, 0, 0, 2, 0, 1, 1, 1, 1, 0},
  /*cost edits*/ {{41, 0}, {1, -0.0030000000000000001}, {40, 0}, {19, 3000}, {27, 1}},
  /*col edits*/ {},
  /*row edits*/ {}},
  };
  return cases;
}

// Cost-edit rounds whose primal phase 2 ended on an unblocked
// improving ray.  seed 11: an empty column with cost -1.8 (native: Unknown);
// the ray e_j is exact, the claim stands.  seed 15: native Optimal -188.24,
// but the exact ray (rational arithmetic) is unblocked with c^T r = -2.2e-3
// per unit of x_3 while x_45 moves by 5e4 (native's dual tolerance hides
// it); the float ray leaves rounding residue on equality rows, so the claim
// is declined.  Either way: Unbounded only with an exact certificate.
const std::vector<CostRegression>& unboundedRegressions() {
  static const std::vector<CostRegression> cases = {
{"costedit seed 11 trial 1521 m=27 n=42 round 0", 0, 1, 1, 3, 1, 0, 27, 2.9314138536780505,
  /*cost*/ {3, -6, -4, -2, 0, 6, -8, 1, 5, 0, 7, -7, -3, 0, 7, 2, -4, 2, 1, 6, -2, 0, 9, 6, 8, 0, 1, 1, 9, 3, 1, 7, -10, -4, 4, 9, 7, -9, 5, 1, 0, 3},
  /*col_lower*/ {3, 0, 2, 0, -inf, 0, 0, 0, 1, -inf, 0, 0, 0, -inf, 0, 0, 0, 0, 0, 0, 0, -inf, 0, 0, 0, -inf, 0, 0, 0, 0, 0, 0, 0, -inf, 0, 1, 0, 0, 0, 0, -inf, 0},
  /*col_upper*/ {3, 4, 2, 5, inf, 3, 2, 2, 1, inf, inf, 2, 4, inf, 5, 1, 1, 5, 2, 4, 5, inf, 4, inf, 3, inf, inf, 5, inf, inf, 3, 1, 0, 5, 2, 1, 3, 3, 3, 5, inf, 1},
  /*row_lower*/ {-inf, -inf, -3.1442079346738421, -11.223875454990829, -29.9522573092272, -inf, 10.540421450233115, -18.319939605802745, -inf, -3.8359080343355805, -inf, -inf, -10.085120516998215, 1, -16.452557457596313, -inf, -inf, -0.20479638134721867, -inf, -5.923620937535806, -7.2861897320303495, -inf, -31.806269804665174, 28.124833191436313, -13.294442133271001, 3.2321066748158436, -inf},
  /*row_upper*/ {-5.8589053556813715, -0.98155051127751092, -3.1442079346738421, inf, inf, -4.6834898870873509, 10.540421450233115, -18.319939605802745, -6.0529678210986582, inf, 7.7125688691612817, -16.157024647062972, -10.085120516998215, 1, -12.634993687801664, -19.559637134998511, 4.8110857966842255, -0.20479638134721867, 13.505242106508307, -3.4158074356091861, inf, -13.112985694361296, -24.613463508295215, 34.695782452513221, -8.0810026024457002, 3.2321066748158436, -7.1990142906946488},
  /*a_start*/ {0, 2, 5, 9, 11, 13, 13, 14, 17, 18, 19, 20, 21, 23, 26, 26, 28, 30, 31, 31, 33, 33, 36, 40, 42, 44, 46, 49, 50, 50, 52, 52, 52, 52, 53, 57, 59, 60, 60, 63, 66, 69, 71},
  /*a_index*/ {4, 8, 4, 5, 11, 21, 22, 23, 26, 1, 8, 10, 16, 25, 6, 12, 17, 18, 18, 24, 22, 1, 16, 0, 2, 23, 4, 20, 10, 24, 12, 12, 23, 9, 15, 24, 5, 9, 23, 24, 3, 15, 23, 24, 4, 11, 6, 18, 19, 18, 9, 12, 1, 9, 17, 21, 23, 13, 18, 20, 7, 9, 14, 4, 15, 26, 14, 22, 25, 21, 25},
  /*a_value*/ {-4, -5, -8, -7, 3, -9, -10, 8, 1, 6, 4, 3, -1, 2, -1, 6, 5, 7, 7, 5, -3, -5, 8, -9, -3, -9, -1, -6, 3, 9, 2, 5, -6, 1, -7, 1, -1, 6, 7, -4, -6, -10, 1, -10, -8, -8, 8, 2, -3, -6, -5, -10, -6, -3, -8, -5, 3, 1, -6, -1, -8, -3, -5, 7, 8, -8, -7, -5, -4, 7, 1},
  /*col_status*/ {0, 1, 0, 1, 1, 0, 2, 0, 0, 3, 0, 2, 1, 1, 0, 0, 0, 0, 0, 0, 2, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 2, 1, 0, 0, 2, 1, 2, 1, 0},
  /*row_status*/ {1, 1, 0, 1, 0, 1, 0, 0, 2, 1, 2, 2, 0, 1, 1, 2, 2, 0, 1, 1, 1, 1, 1, 0, 2, 0, 1},
  /*cost edits*/ {{23, -6}, {10, -7}, {28, -1.8}, {24, -0.80000000000000004}, {35, 9}},
  /*col edits*/ {},
  /*row edits*/ {}},
{"costedit seed 15 trial 1403 m=9 n=44 round 2", 1, 1, 1, 3, 0, 0, 9, 6.068130438075265,
  /*cost*/ {240, 5000, 0, 0, 8000, -0.0070000000000000001, 0.080000000000000002, 0.0060000000000000001, 0.20000000000000001, -0.10000000000000001, -0.20000000000000001, 0.0060000000000000001, 0, -0.70000000000000007, 0, 0.001, 900, 0, 100, -0.30000000000000004, 0, 0.02, 70, 0.070000000000000007, -10, 0.050000000000000003, -0.099999999999999992, 0.001, 0, 0.5, 4000, 0.029999999999999999, 50, -7000, 110, -3000, 0, 0, 0, -2, -500, -0.0060000000000000001, 0.029999999999999999, -0.0070000000000000001},
  /*col_lower*/ {0, 0, -inf, -inf, 0, 0, 0, 0, 20, 0, -inf, 0, -inf, 10, 0, 0, 0, -inf, 0, 0, -inf, 0, 0, 0, -inf, 0, -inf, 0, -inf, 0, 0, 0, 0, 0, 0, -inf, 0, 0, -inf, 0, 0, 0, 0, 0},
  /*col_upper*/ {0.01, 0.0040000000000000001, inf, inf, 0.002, 1000, inf, inf, 20, 500, 50, inf, inf, 10, 0.10000000000000001, 1000, 0.029999999999999999, inf, 0.10000000000000001, 10, inf, inf, 0.20000000000000001, 100, 0.5, inf, 500, inf, inf, 40, 0.001, 100, 0.40000000000000002, 0.002, inf, 0.0050000000000000001, 5, 0, inf, 0, 0.040000000000000001, 3000, 200, 1000},
  /*row_lower*/ {112058.33891378593, -inf, -0.0017545408603350638, -inf, -20766.268231502909, -inf, -39762.818751440922, -inf, 0.00034688266972984685},
  /*row_upper*/ {163713.95478719944, -16274.972754581315, 0.0058921769673440753, -0.0075060824957585226, -14628.8682225023, 57.935692184392863, -34016.485353424388, 235294.19585484074, 0.00034688266972984685},
  /*a_start*/ {0, 3, 7, 9, 11, 11, 15, 17, 20, 22, 24, 25, 27, 30, 30, 32, 35, 36, 38, 41, 43, 45, 49, 51, 53, 55, 57, 61, 61, 64, 65, 67, 70, 71, 75, 79, 81, 85, 90, 92, 97, 99, 100, 101, 101},
  /*a_index*/ {2, 5, 6, 0, 1, 2, 7, 5, 6, 1, 5, 2, 4, 5, 8, 6, 7, 2, 4, 6, 1, 5, 5, 8, 5, 1, 8, 2, 6, 8, 4, 6, 0, 3, 5, 8, 5, 7, 5, 6, 8, 2, 7, 4, 6, 1, 2, 4, 7, 0, 1, 0, 6, 3, 4, 2, 5, 2, 3, 5, 6, 2, 3, 7, 7, 3, 8, 0, 2, 6, 0, 2, 3, 7, 8, 4, 5, 7, 8, 3, 6, 2, 3, 5, 7, 0, 1, 3, 4, 7, 7, 8, 0, 2, 3, 5, 8, 1, 3, 8, 8},
  /*a_value*/ {0.10000000000000001, 700, 900000, 40000000, -10000000, -5, -60000000, 600, 100000, 50000, 50, 3.9999999999999998e-06, 2, -0.002, -3.0000000000000004e-07, 70, -300, 6.0000000000000002e-06, -9, -1, -300, 0.10000000000000001, 0.070000000000000007, 4.0000000000000007e-06, -0.60000000000000009, -5, 8.0000000000000007e-07, -0.0070000000000000001, -9000, -0.00020000000000000001, -70000, -90000, 50, -9.9999999999999995e-07, -0.002, -0.10000000000000001, -0.080000000000000002, 200, -40, 90000, 0.0040000000000000001, 0.001, -6000, -300000, -400000, 30, -1.0000000000000001e-05, 30, -600, 400000, 20000, -500, -90, -0.040000000000000001, -100000, 5.0000000000000002e-05, 0.10000000000000001, -5.0000000000000002e-05, -9.0000000000000006e-05, 0.040000000000000001, -20, 0.001, -0.0030000000000000001, 60000, 2000, -6, -0.20000000000000001, -900, -6.0000000000000002e-05, -50, 300000, -2, 7, 90000000, -0.40000000000000002, 20000, 70, -600000, 0.0050000000000000001, 3, -5000000, 0.0040000000000000001, -0.0060000000000000001, -7, -10000, -30000000, 1000000, 2, -8000000, -60000000, 90000000, -0.40000000000000002, -70000, 0.0050000000000000001, 0.0040000000000000001, 1, 0.00030000000000000003, -400000, -0.80000000000000004, 2.0000000000000002e-07, -8.0000000000000013e-06},
  /*col_status*/ {0, 1, 1, 3, 0, 2, 0, 0, 0, 2, 2, 0, 1, 0, 0, 2, 0, 3, 0, 2, 1, 0, 0, 0, 2, 0, 2, 0, 1, 0, 0, 0, 0, 2, 0, 2, 2, 0, 1, 0, 2, 2, 0, 2},
  /*row_status*/ {0, 1, 0, 1, 0, 1, 2, 2, 0},
  /*cost edits*/ {{5, -0.0063}, {43, -0.0070000000000000001}, {2, -0.10000000000000001}, {28, 0}, {36, -0.90000000000000002}},
  /*col edits*/ {{40, 0, 0.040000000000000001}, {8, 20, 20}, {36, 0, 2}, {39, 0, 0}},
  /*row edits*/ {}},
  };
  return cases;
}

void testUnboundedRegressions() {
  int certified = 0, declined = 0;
  for (const CostRegression& c : unboundedRegressions()) {
    LpModel md;
    md.num_col = int(c.cost.size());
    md.num_row = c.m;
    md.offset = c.offset;
    md.col_cost = c.cost;
    md.col_lower = c.colLower;
    md.col_upper = c.colUpper;
    md.row_lower = c.rowLower;
    md.row_upper = c.rowUpper;
    md.a_start.assign(c.aStart.begin(), c.aStart.end());
    md.a_index.assign(c.aIndex.begin(), c.aIndex.end());
    md.a_value = c.aValue;
    DualSimplex ds;
    ds.config().primalPricing = c.primalPricing;
    ds.config().primalExactWeights = c.primalExactWeights != 0;
    ds.config().primalPerturb = c.primalPerturb != 0;
    ds.config().primalPerturbAfter = c.primalPerturbAfter;
    ds.config().entryPerturb = c.entryPerturb != 0;
    const std::string tag = std::string("unbounded regression ") + c.name;
    check(ds.load(md), tag + " load");
    LpBasis b;
    b.valid = true;
    b.exact = true;
    for (int v : c.colStatus) b.col_status.push_back(LpBasisStatus(v));
    for (int v : c.rowStatus) b.row_status.push_back(LpBasisStatus(v));
    Request req;
    const Result r0 = ds.solveFromBasis(b, req);
    check(r0.status == Status::kOptimal, tag + " start " + statusName(r0.status));
    Edits ed;
    ed.costs = c.costs;
    ed.cols = c.cols;
    ed.rows = c.rows;
    for (const CostEdit& e : c.costs) md.col_cost[size_t(e.index)] = e.cost;
    for (const BoundEdit& e : c.cols) {
      md.col_lower[size_t(e.index)] = e.lower;
      md.col_upper[size_t(e.index)] = e.upper;
    }
    for (const BoundEdit& e : c.rows) {
      md.row_lower[size_t(e.index)] = e.lower;
      md.row_upper[size_t(e.index)] = e.upper;
    }
    Request q;
    q.method = Method(c.method);
    const Result r = ds.solve(ed, q);
    std::string why;
    if (r.status == Status::kUnbounded) {
      ++certified;
      const bool ok = unboundedCheck(md, ds, &why);
      check(ok, tag + " certificate: " + why);
    } else {
      ++declined;
      check(r.status == Status::kUnreliable, tag + " status " + statusName(r.status));
    }
  }
  check(certified == 1 && declined == 1, "unbounded regressions: certified " + std::to_string(certified) +
                                             " declined " + std::to_string(declined));
  std::cout << "unbounded regressions: certified=" << certified << " declined=" << declined << '\n';
}

void testCostEditRegressions() {
  for (const CostRegression& c : costRegressions()) {
    {
      LpModel md;
      md.num_col = int(c.cost.size());
      md.num_row = c.m;
      md.offset = c.offset;
      md.col_cost = c.cost;
      md.col_lower = c.colLower;
      md.col_upper = c.colUpper;
      md.row_lower = c.rowLower;
      md.row_upper = c.rowUpper;
      md.a_start.assign(c.aStart.begin(), c.aStart.end());
      md.a_index.assign(c.aIndex.begin(), c.aIndex.end());
      md.a_value = c.aValue;
      DualSimplex ds;
      ds.config().primalPricing = c.primalPricing;
      ds.config().primalExactWeights = c.primalExactWeights != 0;
      ds.config().primalPerturb = c.primalPerturb != 0;
      ds.config().primalPerturbAfter = c.primalPerturbAfter;
      ds.config().entryPerturb = c.entryPerturb != 0;
      const std::string tag = std::string("costreg ") + c.name;
      check(ds.load(md), tag + " load");
      LpBasis b;
      b.valid = true;
      b.exact = true;
      for (int v : c.colStatus) b.col_status.push_back(LpBasisStatus(v));
      for (int v : c.rowStatus) b.row_status.push_back(LpBasisStatus(v));
      Request req;
      const Result r0 = ds.solveFromBasis(b, req);
      check(r0.status == Status::kOptimal, tag + " start " + statusName(r0.status));
      Edits ed;
      ed.costs = c.costs;
      ed.cols = c.cols;
      ed.rows = c.rows;
      for (const CostEdit& e : c.costs) md.col_cost[size_t(e.index)] = e.cost;
      for (const BoundEdit& e : c.cols) {
        md.col_lower[size_t(e.index)] = e.lower;
        md.col_upper[size_t(e.index)] = e.upper;
      }
      for (const BoundEdit& e : c.rows) {
        md.row_lower[size_t(e.index)] = e.lower;
        md.row_upper[size_t(e.index)] = e.upper;
      }
      Request q;
      q.method = Method(c.method);
      const Result r = ds.solve(ed, q);
      const Reference ref = referenceSolve(md);
      RandomStats st;
      checkResult(tag, md, ds, r, ref, inf, st);
      check(r.status == Status::kOptimal && ref.status == HighsModelStatus::kOptimal &&
                std::fabs(r.objective - ref.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective)),
            tag + " " + statusName(r.status) + " " + fmt(r.objective) + " native " + fmt(ref.objective));
    }
  }
  std::cout << "costedit regressions: " << costRegressions().size() << " cases\n";
}

void testCostEdits() {
  testCostEditHand();
  testUnboundedRegressions();
  testZeroCostRay();
  testCostEditRegressions();
  std::vector<uint32_t> seeds = {20261019u};
  int trials = 160;
  if (std::getenv("BEERS_TEST_LP_FUZZ")) {
    seeds = {1, 2, 3, 4, 5, 6};
    trials = 2000;
  }
  if (const char* t = std::getenv("BEERS_TEST_LP_FUZZ_TRIALS")) trials = std::atoi(t);
  if (const char* sl = std::getenv("BEERS_TEST_LP_FUZZ_SEEDS")) {
    seeds.clear();
    std::stringstream ss(sl);
    std::string item;
    while (std::getline(ss, item, ',')) seeds.push_back(uint32_t(std::stoul(item)));
  }
  for (uint32_t seed : seeds) {
    RandomStats st;
    CostStats cs;
    const int before = g_failures;
    testCostEditSeed(seed, trials, st, cs);
    std::cout << "costedit seed " << seed << " trials=" << trials << ": solves=" << st.solves
              << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " unbounded=" << st.unbounded
              << " unreliable=" << st.unreliable << " tolerance_level=" << st.toleranceLevel
              << " native_contradicted=" << st.nativeContradicted << " limits=" << st.limits << " (bounded "
              << st.limitBounds << ") primal_entries=" << cs.primalEntries << " primal_it=" << cs.primalIterations
              << " dual_it=" << cs.dualIterations << " cleanup_runs=" << cs.cleanupRuns
              << " bound_perturbations=" << cs.boundPerturbations << " flips=" << cs.primalFlips
              << " rebuilds=" << cs.rebuilds << " mid_restores=" << cs.midRestores
              << " end_restores=" << cs.endRestores << " failures=" << g_failures - before << '\n';
    check(cs.primalEntries > 0, "costedit: primal phase 2 never entered");
  }
}

// Proposed test 4, deterministic: the release LP of the cleanup test leaves
// cost shifts outstanding at an iteration limit of 0 and 1; checkpoint
// there, 3 edit rounds, activate, compare the whole state, then the next
// solve at the checkpoint's bounds must match a cold solve.
// A primal tolerance changed in place: the loose optimum whose basic
// column sits 5e-7 outside its bound is accepted at 1e-6 without a pivot;
// at 1e-9 the same state is re-tested, pivoted and returned feasible at
// 1e-9, with no reload.  Checkpoints follow the tolerance they are
// activated under, whichever one they were taken under.
void testPrimalToleranceInPlace() {
  // min x + 2 y, x + y >= 3, 0 <= x, y <= 10.
  LpModel md;
  md.num_col = 2;
  md.num_row = 1;
  md.sense = LpSense::kMinimize;
  md.col_cost = {1, 2};
  md.col_lower = {0, 0};
  md.col_upper = {10, 10};
  md.row_lower = {3};
  md.row_upper = {inf};
  md.a_start = {0, 1, 2};
  md.a_index = {0, 0};
  md.a_value = {1, 1};
  const double loose = 1e-6, tight = 1e-9, gap = 5e-7, ub = 3 - gap;
  DualSimplex ds;
  ds.tolerances().primal = loose;
  check(ds.load(md), "tolerance in place: load");
  Result r = ds.solveFromBasis(LpBasis(), Request());
  check(r.status == Status::kOptimal && std::fabs(r.objective - 3) <= 1e-12, "tolerance in place: base solve");
  Edits ed;
  ed.cols.push_back({0, 0.0, ub});
  r = ds.solve(ed, Request());
  check(r.status == Status::kOptimal && r.zeroPivot && ds.colValue(0) == 3.0,
        std::string("tolerance in place: the loose tolerance accepts the point ") + statusName(r.status));
  Checkpoint atLoose;
  ds.checkpoint(atLoose);
  const auto feasibleAt = [&](double tol) {
    return ds.colValue(0) <= ub + tol && ds.colValue(0) >= -tol && ds.colValue(1) >= -tol &&
           ds.colValue(0) + ds.colValue(1) >= 3 - tol;
  };
  const int64_t cold = ds.counters().coldSolves;
  ds.setPrimalTolerance(tight);
  check(ds.tolerances().primal == tight && ds.hasState(), "tolerance in place: state kept");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.iterations >= 1 && !r.zeroPivot,
        std::string("tolerance in place: the tight solve pivots ") + statusName(r.status));
  check(feasibleAt(tight), "tolerance in place: feasible at the tight tolerance");
  check(std::fabs(r.objective - (3 + gap)) <= 1e-9, "tolerance in place: tight objective");
  Checkpoint atTight;
  ds.checkpoint(atTight);
  // The loose checkpoint under the tight tolerance: tested again.
  check(ds.activate(atLoose), "tolerance in place: activate the loose checkpoint");
  check(ds.colValue(0) == 3.0, "tolerance in place: the loose checkpoint's point");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.iterations >= 1 && feasibleAt(tight),
        "tolerance in place: a loose checkpoint is solved at the tight tolerance");
  // Back at the loose tolerance both checkpoints are optimal as they are.
  ds.setPrimalTolerance(loose);
  check(ds.activate(atTight), "tolerance in place: activate the tight checkpoint");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.zeroPivot && feasibleAt(tight),
        "tolerance in place: the tight point stays at the loose tolerance");
  check(ds.activate(atLoose), "tolerance in place: activate the loose checkpoint again");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.zeroPivot && ds.colValue(0) == 3.0,
        "tolerance in place: the loose checkpoint under its own tolerance");
  check(ds.counters().coldSolves == cold, "tolerance in place: no cold solve");
}

void testShiftCheckpoint() {
  RandomStats st;
  std::mt19937 rng(7);
  for (int k : {2, 3}) {
    for (int limit : {0, 1}) {
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      LpModel md = toModel(A, std::vector<double>(size_t(k), -1.0), std::vector<double>(size_t(k), 0.0),
                           std::vector<double>(size_t(k), 5.0), std::vector<double>(size_t(k), -inf),
                           std::vector<double>(size_t(k), 10.0));
      const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
      DualSimplex ds;
      check(ds.load(md), "shift-checkpoint load");
      Request req;
      LpBasis none;
      ds.solveFromBasis(none, req);
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      Request lreq;
      lreq.iterationLimit = limit;
      const Result r = ds.solve(ed, lreq);
      const std::string tag = "shift-checkpoint k=" + std::to_string(k) + " limit=" + std::to_string(limit);
      if (r.status != Status::kIterationLimit || ds.state().shifted.empty()) {
        check(r.status == Status::kOptimal || r.status == Status::kIterationLimit,
              tag + ": status " + statusName(r.status));
        continue;
      }
      check(!r.objectiveIsBound && r.objective == -inf,
            tag + ": limit with a shift on an infinite side must not export a bound (" + fmt(r.objective) + ")");
      shiftCutoffRestore(tag, rng, md, ds, inf, cl0, cu0, st);
    }
  }
  check(st.shiftCutoffRestores > 0, "shift-checkpoint: no restore with outstanding shifts was exercised");
  std::cout << "shift-checkpoint: restores=" << st.shiftCutoffRestores << '\n';
}

// ---- workload replays ----------------------------------------------------------

// Current epoch model (costs/matrix) of a replay; bounds are passed separately.
const LpModel& toModelRef(lpreplay::Replayer& rp, const lpreplay::Workload& w, size_t k) {
  (void)rp;
  // Keyed by path and epoch (a Workload object may be reused at the same
  // address for the next trace).
  static std::string lastPath;
  static int lastModel = -1;
  static LpModel cached;
  if (lastPath != w.path || lastModel != w.modelOf[k]) {
    cached = lpreplay::toLpModel(w.models[size_t(w.modelOf[k])]);
    lastPath = w.path;
    lastModel = w.modelOf[k];
  }
  return cached;
}

struct TraceSpec {
  const char* name;
  int64_t maxRecords;  // 0 = all
};

std::string workloadDir() {
  if (const char* env = std::getenv("BEERS_TEST_LP_WORKLOAD_DIR")) return env;
  return "";
}

bool fileExists(const std::string& p) {
  std::FILE* f = std::fopen(p.c_str(), "rb");
  if (!f) return false;
  std::fclose(f);
  return true;
}

void testWorkload(const TraceSpec& spec, int64_t capOverride) {
  const std::string path = workloadDir() + "/" + spec.name + ".pinwl";
  if (!fileExists(path)) {
    // Machine-local campaign workloads are OPTIONAL in the default unit run;
    // the registered fixture test beers_unit_lp_dual_simplex_workload
    // generates its workload at test time and sets BEERS_TEST_LP_FIXTURE_REQUIRED=1.
    const char* req = std::getenv("BEERS_TEST_LP_FIXTURE_REQUIRED");
    if (req && std::atoi(req) != 0)
      check(false, std::string("workload ") + spec.name + ": required fixture missing: " + path);
    else
      std::cout << "workload " << spec.name << ": OPTIONAL, skipped (no " << path
                << "; set BEERS_TEST_LP_WORKLOAD_DIR or run ctest -R beers_unit_lp_dual_simplex_workload)\n";
    return;
  }
  const int64_t cap = capOverride > 0 ? capOverride : spec.maxRecords;
  lpreplay::Workload w;
  lpreplay::loadWorkload(path, cap, w);
  lpreplay::Replayer rp(w);
  rp.exactWeightsOnRestore = std::getenv("BEERS_TEST_LP_UNIT_RESTORE") == nullptr;
  rp.engine().config().debugObjective = std::getenv("BEERS_TEST_LP_DEBUG_OBJ") != nullptr;
  if (std::getenv("BEERS_TEST_LP_FULL_VERIFY")) rp.engine().config().incrementalVerify = false;
  const int kktEvery = std::getenv("BEERS_TEST_LP_KKT_EVERY") ? std::atoi(std::getenv("BEERS_TEST_LP_KKT_EVERY")) : 1;
  int64_t required = 0, agree = 0, prune = 0, disagree = 0, unreliable = 0, flagged = 0;
  int64_t uncertifiedCutoffs = 0;
  int64_t refereed = 0, toleranceLevel = 0, uncertified = 0, kktFail = 0, kktChecked = 0, infeasible = 0, cutoffs = 0;
  int64_t ourIt[4] = {}, natIt[4] = {}, calls[4] = {};
  int64_t paths[lpreplay::kPathCount] = {};
  std::map<std::string, int64_t> unreliableByReason;
  int reported = 0;
  const auto wall0 = std::chrono::steady_clock::now();
  const uint64_t tsc0 = tsc();
  double engineSeconds = 0;
  for (size_t k = 0; k < w.records.size(); ++k) {
    const lpwl::Record& rec = w.records[k];
    const lpreplay::Outcome o = rp.step(k);
    if (o.loadFailed) {
      check(false, std::string(spec.name) + ": model load failed at serial " + std::to_string(rec.serial));
      return;
    }
    const beers::lp::Result& r = o.result;
    engineSeconds += r.seconds;
    const int kind = rec.kind & 3;
    ++calls[kind];
    ourIt[kind] += r.iterations;
    natIt[kind] += std::max<int64_t>(0, rec.iterations);
    ++paths[o.path];
    if (r.status == Status::kUnreliable) unreliableByReason[declineName(r.reason)]++;
    if (r.status == Status::kInfeasible) {
      ++infeasible;
      std::string why;
      const bool cert = farkasCheck(toModelRef(rp, w, k), rp.colLower(), rp.colUpper(),
                                    rp.rowLower(), rp.rowUpper(), rp.engine(), &why);
      if (!cert) {
        ++uncertified;
        check(false, std::string(spec.name) + ": uncertified infeasible serial " +
                         std::to_string(rec.serial) + " " + why);
      }
    }
    if (r.status == Status::kCutoff) {
      ++cutoffs;
      const double L = lagrangeCheck(toModelRef(rp, w, k), rp.colLower(), rp.colUpper(), rp.rowLower(),
                                     rp.rowUpper(), rp.engine());
      if (!(L > w.cutoff[k]) || !(r.objective > w.cutoff[k])) {
        ++uncertifiedCutoffs;
        check(false, std::string(spec.name) + ": uncertified cutoff serial " + std::to_string(rec.serial) +
                         " L=" + fmt(L) + " engine " + fmt(r.objective) + " cutoff " + fmt(w.cutoff[k]));
      }
    }
    if (r.status == Status::kOptimal && kktEvery > 0 && (k % size_t(kktEvery)) == 0) {
      ++kktChecked;
      const Kkt kk = kktCheck(toModelRef(rp, w, k), rp.colLower(), rp.colUpper(), rp.rowLower(),
                              rp.rowUpper(), rp.engine());
      if (!kk.ok(1e-7)) {
        ++kktFail;
        if (reported++ < 10)
          check(false, std::string(spec.name) + ": KKT serial " + std::to_string(rec.serial) +
                           " path " + lpreplay::pathName(o.path) + " " + kk.str());
      }
    }
    if (rec.captured_disagrees) {
      ++flagged;
      continue;
    }
    bool pe = false;
    const int a = lpreplay::agreement(r, rec.model_status, rec.objective, w.cutoff[k], &pe);
    const bool req = rec.model_status == 7 || rec.model_status == 8 || rec.model_status == 11;
    if (!req) continue;
    ++required;
    if (r.status == Status::kUnreliable || a == lpreplay::kAgreeNotRequired) {
      ++unreliable;
    } else if (a == lpreplay::kAgree) {
      ++agree;
      prune += pe;
    } else {
      // Referee: a from-scratch native solve of the same LP.  The dump's
      // native answer is warm and within native tolerances; when the fresh
      // solve agrees with us, the record counts as refereed agreement.
      {
        LpModel md = toModelRef(rp, w, k);
        md.col_lower = rp.colLower();
        md.col_upper = rp.colUpper();
        md.row_lower = rp.rowLower();
        md.row_upper = rp.rowUpper();
        const Reference ref = referenceSolve(md);
        const int a2 = lpreplay::agreement(r, int(ref.status), ref.objective, w.cutoff[k], nullptr);
        if (a2 == lpreplay::kAgree) {
          ++agree;
          ++refereed;
          continue;
        }
      }
      // Tolerance-level: both optimal, ours KKT-clean (1e-7), objectives
      // within 1e-6 relative (ill-conditioned bases; general30 has a 6e13
      // coefficient range).  Counted separately, not a failure.
      if (!std::getenv("BEERS_TEST_LP_STRICT_TOLERANCE") && r.status == Status::kOptimal && rec.model_status == 7 &&
          std::fabs(r.objective - rec.objective) <= 1e-6 * std::max(1.0, std::fabs(rec.objective))) {
        LpModel md = toModelRef(rp, w, k);
        const Kkt kk = kktCheck(md, rp.colLower(), rp.colUpper(), rp.rowLower(), rp.rowUpper(),
                                rp.engine());
        if (kk.primal <= 1e-7 && kk.dual <= 1e-7) {
          ++toleranceLevel;
          continue;
        }
      }
      ++disagree;
      if (reported++ < 20)
        check(false, std::string(spec.name) + ": disagree serial " + std::to_string(rec.serial) +
                         " kind " + lpwl::kindName(kind) + " path " + lpreplay::pathName(o.path) +
                         " ours " + statusName(r.status) + " " + fmt(r.objective) + " native " +
                         std::to_string(rec.model_status) + " " + fmt(rec.objective) + " cutoff " +
                         fmt(w.cutoff[k]));
    }
  }
  std::cout << "workload " << spec.name << ": records=" << w.records.size()
            << " options=" << w.haveOptions << " required=" << required << " agree=" << agree
            << " (prune-equivalent " << prune << ", refereed " << refereed << ") tolerance_level="
            << toleranceLevel << " disagree=" << disagree
            << " unreliable=" << unreliable << " flagged=" << flagged << " infeasible=" << infeasible
            << " uncertified=" << uncertified << " cutoff=" << cutoffs
            << " uncertified_cutoff=" << uncertifiedCutoffs << " kkt_checked=" << kktChecked
            << " kkt_fail=" << kktFail << '\n';
  std::cout << "  paths:";
  for (int p = 0; p < lpreplay::kPathCount; ++p)
    std::cout << ' ' << lpreplay::pathName(p) << '=' << paths[p];
  {
    // A required fixture must actually exercise the replay: records, solves
    // the native outcome is compared with, and the per-record options
    // sidecar (so the cutoffs are the recorded ones, not +inf).  The small
    // bmilplib_110_10 fixture reaches no checkpoint restore (its 38 records
    // run warm, cold and epoch paths only); the checkpoint path is covered by
    // the synthetic parts (hand / random / cost / rows).
    const char* req = std::getenv("BEERS_TEST_LP_FIXTURE_REQUIRED");
    if (req && std::atoi(req) != 0) {
      const std::string t = std::string("workload ") + spec.name + ": required fixture ";
      check(!w.records.empty() && required > 0, t + "replayed no record");
      check(w.haveOptions, t + "has no .pinopt sidecar (run beers-lp-bench --extract-options)");
    }
  }
  std::cout << "  checkpoints saved=" << rp.checkpointsSaved() << " hits=" << rp.checkpointHits()
            << " misses=" << rp.checkpointMisses() << '\n';
  std::cout << "  iterations ours/native:";
  for (int kd = 0; kd < 4; ++kd)
    if (calls[kd])
      std::cout << ' ' << lpwl::kindName(kd) << '=' << ourIt[kd] << '/' << natIt[kd];
  const Counters& c = rp.engine().counters();
  std::cout << "\n  counters: shifts edit=" << c.shiftsEdit << " install=" << c.shiftsInstall
            << " ratio=" << c.shiftsRatio << " removals=" << c.shiftRemovals
            << " cleanupFlips=" << c.cleanupFlips << " primalCleanups=" << c.primalCleanups
            << " primalIters=" << c.primalIterations << " unprovenRows=" << c.unprovenRows
            << " stalls=" << c.stalls << " refactors=" << c.refactors
            << " maxDualDrift=" << c.maxDualDrift << " rejected=" << c.rejectedRows;
  {
    // Cost of the Optimal verification (M2-review MED 4): rdtsc cycles of
    // verifyOptimal, converted with the TSC rate measured over the replay.
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    const double ghz = wall > 0 ? double(tsc() - tsc0) / wall * 1e-9 : 0;
    const double vsec = ghz > 0 ? double(c.cycles[7]) / (ghz * 1e9) : 0;
    std::cout << "\n  verify: n=" << c.verifications << " failures=" << c.verifyFailures
              << " total_ms=" << fmt(vsec * 1e3) << " us_per=" << fmt(c.verifications ? vsec * 1e6 / double(c.verifications) : 0)
              << " engine_solve_ms=" << fmt(engineSeconds * 1e3)
              << " share=" << fmt(engineSeconds > 0 ? vsec / engineSeconds : 0);
  }
  std::cout << "\n  unreliable:";
  for (auto& kv : unreliableByReason) std::cout << ' ' << kv.first << '=' << kv.second;
  std::cout << '\n';
}

void testWorkloads() {
  const TraceSpec specs[] = {
      {"general30-30-10-20-20-2", 0}, {"enigma-0.500000", 0},  {"cap6000-0.900000", 3000},
      {"interKP-300-100-4-1", 0},     {"bmilplib_410_10", 0},  {"xuLarge1000-1", 0},
      {"OR30x250-0.50_1.dat-50", 3000}, {"OR5x250-0.50_9.dat-50", 0}, {"OR10x500-0.50_6.dat-0", 0},
  };
  std::set<std::string> only;
  if (const char* env = std::getenv("BEERS_TEST_LP_WORKLOADS")) {
    std::stringstream ss(env);
    std::string item;
    while (std::getline(ss, item, ',')) only.insert(item);
  }
  const int64_t cap = std::getenv("BEERS_TEST_LP_WORKLOAD_RECORDS")
                          ? std::atoll(std::getenv("BEERS_TEST_LP_WORKLOAD_RECORDS"))
                          : 0;
  for (const TraceSpec& s : specs) {
    if (!only.empty() && !only.count(s.name)) continue;
    only.erase(s.name);
    const auto t0 = std::chrono::steady_clock::now();
    testWorkload(s, cap);
    std::cout << "  seconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
              << '\n';
  }
  // Names outside the unit set (BEERS_TEST_LP_WORKLOADS, any trace in the
  // workload directory) replay in full.
  for (const std::string& name : only) {
    const TraceSpec s{name.c_str(), 0};
    const auto t0 = std::chrono::steady_clock::now();
    testWorkload(s, cap);
    std::cout << "  seconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
              << '\n';
  }
}


// Cost-edit sequences on workload LPs (M6a): the epoch model of a trace,
// solved cold, then rounds of sparse cost edits (cleanup-like: zero-cost
// columns to 1 and back, costed columns rescaled or zeroed; costs only
// point at finite sides) on three engines with the same edits:
//   A kAuto (primal phase 2 when the edited state is primal feasible),
//   B kDual (C3 path: flips / shifts, dual iterations, primal cleanup),
// both with the entry perturbation off (the cleanup instance's setting),
// and C, the same LP under random bound edits only (pure dual iterations,
// default settings).  Every A and B result is checked against a native
// solve of the edited LP (certificates, objective at 1e-7).  Reports
// iterations and wall per solve and per iteration, and the rdtsc split of
// the primal iterations against the dual ones.
// BEERS_TEST_LP_PARTS=costwl; BEERS_TEST_LP_COSTWL=name1,...; BEERS_TEST_LP_COSTWL_ROUNDS.
void testCostWorkloads() {
  std::vector<std::string> names = {"general30-30-10-20-20-2", "enigma-0.500000", "interKP-300-100-4-1",
                                    "OR5x250-0.50_9.dat-50", "bmilplib_410_10", "cap6000-0.900000"};
  if (const char* env = std::getenv("BEERS_TEST_LP_COSTWL")) {
    names.clear();
    std::stringstream ss(env);
    std::string item;
    while (std::getline(ss, item, ',')) names.push_back(item);
  }
  const int rounds = std::getenv("BEERS_TEST_LP_COSTWL_ROUNDS") ? std::atoi(std::getenv("BEERS_TEST_LP_COSTWL_ROUNDS")) : 40;
  for (const std::string& name : names) {
    std::string path = workloadDir() + "/" + name + ".pinwl";
    if (!fileExists(path)) {
      const std::string alt = workloadDir() + "/../r1/workloads/" + name + ".pinwl";
      if (!fileExists(alt)) {
        std::cout << "costwl " << name << ": skipped\n";
        continue;
      }
      path = alt;
    }
    lpreplay::Workload w;
    lpreplay::loadWorkload(path, 1, w);
    if (w.models.empty()) continue;
    LpModel md = lpreplay::toLpModel(w.models[0]);
    if (md.sense == LpSense::kMaximize) {
      std::cout << "costwl " << name << ": maximize, skipped\n";
      continue;
    }
    DualSimplex A, B, C;
    A.config().entryPerturb = false;
    B.config().entryPerturb = false;
    // BEERS_TEST_LP_COSTWL_LANE=1: the lambda-cleanup lane's configuration
    // (approximate DSE update, tolP 1e-9).
    if (const char* e = std::getenv("BEERS_TEST_LP_COSTWL_LANE"))
      if (std::atoi(e) != 0)
        for (DualSimplex* x : {&A, &B, &C}) {
          x->config().weightUpdate = 2;
          x->tolerances().primal = 1e-9;
        }
    if (!A.load(md) || !B.load(md) || !C.load(md)) {
      check(false, "costwl " + name + " load");
      continue;
    }
    Request req;
    LpBasis none;
    const Result ra = A.solveFromBasis(none, req), rb = B.solveFromBasis(none, req),
                    rc = C.solveFromBasis(none, req);
    if (ra.status != Status::kOptimal || rb.status != Status::kOptimal || rc.status != Status::kOptimal) {
      std::cout << "costwl " << name << ": cold solve not optimal, skipped\n";
      continue;
    }
    std::mt19937 rng(17);
    std::uniform_real_distribution<double> U(0, 1);
    const std::vector<double> c0 = md.col_cost;
    std::vector<int> zeroCost, costed;
    for (int j = 0; j < md.num_col; ++j) {
      if (!std::isfinite(md.col_lower[size_t(j)]) || md.col_lower[size_t(j)] == md.col_upper[size_t(j)]) continue;
      (c0[size_t(j)] == 0 ? zeroCost : costed).push_back(j);
    }
    LpModel mdC = md;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    RandomStats stA, stB, stC;
    const Counters a0 = A.counters(), b0 = B.counters(), cc0 = C.counters();
    double secA = 0, secB = 0, secC = 0;
    int64_t itA = 0, itB = 0, itC = 0;
    int agree = 0;
    for (int round = 0; round < rounds; ++round) {
      Edits ed;
      const int ne = 1 + int(U(rng) * 8);
      for (int e = 0; e < ne; ++e) {
        const bool z = !zeroCost.empty() && (costed.empty() || U(rng) < 0.7);
        const std::vector<int>& pool = z ? zeroCost : costed;
        if (pool.empty()) break;
        const int j = pool[size_t(U(rng) * double(pool.size()))];
        double c;
        if (z)
          c = md.col_cost[size_t(j)] == 0 ? 1.0 : 0.0;
        else
          c = U(rng) < 0.3 ? 0.0 : c0[size_t(j)] * (0.5 + U(rng));
        if (c < 0 && !std::isfinite(md.col_upper[size_t(j)])) c = 0;
        md.col_cost[size_t(j)] = c;
        ed.costs.push_back({LpIndex(j), c});
      }
      const Reference ref = referenceSolve(md);
      Request qa = req, qb = req;
      qb.method = Method::kDual;
      const std::string tag = "costwl " + name + " round " + std::to_string(round);
      const Result wa = A.solve(ed, qa);
      checkResult(tag + " auto", md, A, wa, ref, inf, stA);
      const Result wb = B.solve(ed, qb);
      checkResult(tag + " dual", md, B, wb, ref, inf, stB);
      secA += wa.seconds;
      secB += wb.seconds;
      itA += wa.iterations;
      itB += wb.iterations;
      if (wa.status == Status::kOptimal && wb.status == Status::kOptimal &&
          std::fabs(wa.objective - wb.objective) <= 1e-7 * std::max(1.0, std::fabs(wb.objective)))
        ++agree;
      if (wa.status == Status::kUnreliable || wb.status == Status::kUnreliable) break;
      // C: bound edits only.
      Edits be = randomEdits(rng, mdC, C, cl0, cu0);
      const Result wc = C.solve(be, req);
      secC += wc.seconds;
      itC += wc.iterations;
      if (wc.status == Status::kUnreliable) {
        C.solveFromBasis(none, req, WeightMode::kExactIfSmall, &be);
        ++stC.unreliable;
      }
    }
    const Counters& a1 = A.counters();
    const Counters& b1 = B.counters();
    const Counters& c1 = C.counters();
    auto per = [](double s, int64_t it) { return it > 0 ? s * 1e6 / double(it) : 0.0; };
    uint64_t pc = 0, dcA = 0, dcC = 0;
    for (int k = 0; k < 6; ++k) pc += a1.primalCycles[k] - a0.primalCycles[k];
    for (int k = 1; k <= 8; ++k) {
      dcA += a1.cycles[k] - a0.cycles[k];
      dcC += c1.cycles[k] - cc0.cycles[k];
    }
    const int64_t pIt = a1.primalPhase2Iterations - a0.primalPhase2Iterations;
    const int64_t dItA = a1.iterations - a0.iterations;
    const int64_t dItC = c1.iterations - cc0.iterations;
    std::cout << "costwl " << name << " m=" << md.num_row << " n=" << md.num_col << " rounds=" << rounds
              << "\n  A auto: solves=" << stA.solves << " optimal=" << stA.optimal << " unreliable=" << stA.unreliable
              << " it/solve=" << fmt(double(itA) / std::max(1, stA.solves)) << " (primal " << pIt << ", dual " << dItA
              << ", entries " << a1.primalEntries - a0.primalEntries << ", perturbs "
              << a1.boundPerturbations - a0.boundPerturbations << ", flips " << a1.primalFlips - a0.primalFlips
              << ") us/solve=" << fmt(secA * 1e6 / std::max(1, stA.solves)) << " us/it=" << fmt(per(secA, itA))
              << "\n  B dual: solves=" << stB.solves << " optimal=" << stB.optimal << " unreliable=" << stB.unreliable
              << " it/solve=" << fmt(double(itB) / std::max(1, stB.solves)) << " (dual "
              << b1.iterations - b0.iterations << ", cleanup primal " << b1.primalIterations - b0.primalIterations
              << ") us/solve=" << fmt(secB * 1e6 / std::max(1, stB.solves)) << " us/it=" << fmt(per(secB, itB))
              << "\n  C bounds: it/solve=" << fmt(double(itC) / std::max(1, rounds)) << " us/it=" << fmt(per(secC, itC))
              << "\n  cycles/it: primal kernels " << fmt(pIt ? double(pc) / double(pIt) : 0) << " [price "
              << fmt(pIt ? double(a1.primalCycles[0] - a0.primalCycles[0]) / double(pIt) : 0) << " ftran "
              << fmt(pIt ? double(a1.primalCycles[1] - a0.primalCycles[1]) / double(pIt) : 0) << " ratio "
              << fmt(pIt ? double(a1.primalCycles[2] - a0.primalCycles[2]) / double(pIt) : 0) << " btran+price "
              << fmt(pIt ? double(a1.primalCycles[3] - a0.primalCycles[3]) / double(pIt) : 0) << " tau "
              << fmt(pIt ? double(a1.primalCycles[4] - a0.primalCycles[4]) / double(pIt) : 0) << " update "
              << fmt(pIt ? double(a1.primalCycles[5] - a0.primalCycles[5]) / double(pIt) : 0)
              << "]; dual kernels (C) " << fmt(dItC ? double(dcC) / double(dItC) : 0) << "; edit entry/solve "
              << fmt(double(a1.primalCycles[6] - a0.primalCycles[6]) / std::max(1, stA.solves))
              << "\n  agree A/B optimal=" << agree << '\n';
  }
}
}  // namespace

// ---- M9 row events (Addendum G) -------------------------------------------------

// Model of the row-event tests: the dense matrix plus the bounds/costs of
// the LpModel the engine sees (bound edits go through md).
struct RowModel {
  Dense A;
  LpModel md;
  void rebuild() {
    LpModel next = toModel(A, md.col_cost, md.col_lower, md.col_upper, md.row_lower, md.row_upper, md.offset);
    md = next;
  }
};

// Eta-mode configurations of the row-event tests.
struct EtaConfig {
  const char* name;
  int compact;     // DualSimplex::compactEtas
  FtMode ft;       // DualSimplex::ftMode
};
const EtaConfig kEtaConfigs[3] = {{"full", 0, FtMode::kOff}, {"compact", 1, FtMode::kOff}, {"ft", 1, FtMode::kOn}};

void loadWithConfig(DualSimplex& ds, const LpModel& md, const EtaConfig& cfg) {
  // BEERS_TEST_LP_PFI_FT=on|auto replaces the PFI configs' kOff (e.g. auto:
  // the full/compact epochs then run the FT shadow structure).
  FtMode ft = cfg.ft;
  if (const char* pfiFt = std::getenv("BEERS_TEST_LP_PFI_FT"))
    if (ft == FtMode::kOff)
      ft = std::string(pfiFt) == "on" ? FtMode::kOn : std::string(pfiFt) == "auto" ? FtMode::kAuto : FtMode::kOff;
  ds.config().ftMode = ft;
  ds.config().compactEtas = cfg.compact;
  ds.load(md);
}

// Appends k random cut rows (violated, loose or equality at the current
// point) to the model and the engine.
void appendCuts(std::mt19937& rng, RowModel& M, DualSimplex& ds, int k) {
  std::uniform_real_distribution<double> U(0, 1);
  std::vector<double> x;
  ds.getColValues(x);
  const int n = M.A.n;
  std::vector<double> lo, up, val;
  std::vector<LpIndex> start{0}, index;
  Dense B{M.A.m + k, n, std::vector<double>(size_t(M.A.m + k) * size_t(n), 0.0)};
  std::copy(M.A.a.begin(), M.A.a.end(), B.a.begin());
  for (int a = 0; a < k; ++a) {
    double act = 0, mag = 0;
    const double dens = 0.1 + 0.5 * U(rng);
    for (int j = 0; j < n; ++j) {
      if (U(rng) >= dens) continue;
      const double v = std::round(U(rng) * 12 - 6);
      if (v == 0) continue;
      index.push_back(j);
      val.push_back(v);
      B.at(M.A.m + a, j) = v;
      act += v * x[size_t(j)];
      mag += std::fabs(v);
    }
    if (index.size() == size_t(start.back())) {  // keep rows nonempty
      const int j = int(U(rng) * n);
      index.push_back(j);
      val.push_back(1.0);
      B.at(M.A.m + a, j) = 1.0;
      act += x[size_t(j)];
      mag += 1;
    }
    start.push_back(LpIndex(index.size()));
    const double kind = U(rng), delta = (0.05 + U(rng)) * (1 + 0.1 * mag);
    double l = -inf, u = inf;
    if (kind < 0.45) u = std::floor(act - delta);         // violated <= cut
    else if (kind < 0.7) l = std::ceil(act + delta);      // violated >= cut
    else if (kind < 0.85) u = act + delta;                // loose
    else if (kind < 0.92) l = u = std::round(act);        // equality
    else { l = act - delta; u = act + delta; }            // boxed, satisfied
    lo.push_back(l);
    up.push_back(u);
  }
  check(ds.appendRows(k, lo.data(), up.data(), start.data(), index.data(), val.data()), "appendRows accepted");
  M.A = B;
  for (int a = 0; a < k; ++a) {
    M.md.row_lower.push_back(lo[size_t(a)]);
    M.md.row_upper.push_back(up[size_t(a)]);
  }
  M.rebuild();
}

// Deletes rows with basic (active = false) or nonbasic (active = true)
// slacks, at most `count`; returns how many.
int deleteSome(std::mt19937& rng, RowModel& M, DualSimplex& ds, bool active, int count, bool* ok = nullptr) {
  std::uniform_real_distribution<double> U(0, 1);
  LpBasis b;
  ds.getBasis(b);
  const int m = M.A.m, n = M.A.n;
  std::vector<uint8_t> del(size_t(m), 0);
  std::vector<int> cand;
  for (int i = 0; i < m; ++i)
    if ((b.row_status[size_t(i)] == LpBasisStatus::kBasic) != active) cand.push_back(i);
  std::shuffle(cand.begin(), cand.end(), rng);
  int k = 0;
  for (int i : cand) {
    if (k >= count || m - k <= 1) break;
    del[size_t(i)] = 1;
    ++k;
  }
  if (k == 0) return 0;
  const bool r = ds.deleteRows(del.data());
  if (ok) *ok = r;
  Dense B{m - k, n, {}};
  B.a.reserve(size_t(m - k) * size_t(n));
  LpModel& md = M.md;
  std::vector<double> rl, ru;
  for (int i = 0; i < m; ++i) {
    if (del[size_t(i)]) continue;
    for (int j = 0; j < n; ++j) B.a.push_back(M.A.at(i, j));
    rl.push_back(md.row_lower[size_t(i)]);
    ru.push_back(md.row_upper[size_t(i)]);
  }
  M.A = B;
  md.row_lower = rl;
  md.row_upper = ru;
  M.rebuild();
  return k;
}

// Exact (scaled) DSE weights of the given positions from the exported rows
// of B^{-1}: w_r = ||e_r^T B'^{-1}||^2, B'^{-1} = diag(1/p) B^{-1} R^{-1}.
double exactWeight(DualSimplex& ds, int r) {
  const int m = ds.numRow(), n = ds.numCol();
  std::vector<double> row(static_cast<size_t>(m));
  if (!ds.basisInverseRow(r, row.data())) return -1;
  const LpData& lp = ds.data();
  const double pr = lp.positionScale(ds.basicHeader()[size_t(r)]);
  double w = 0;
  for (int i = 0; i < m; ++i) {
    const double y = row[size_t(i)] / (pr * lp.rowScale(i));
    w += y * y;
  }
  (void)n;
  return w;
}

struct FreshCompare {
  int compared = 0, optimal = 0, certifiedDisagreements = 0, toleranceLevel = 0, nativeOnly = 0;
  int unboundedTolerance = 0, freshOnly = 0, freshUnboundedTolerance = 0, primalTolerance = 0;
};

// The live engine's answer against a fresh seed of the same model (and the
// certificates / native reference through checkResult).
// A nonbasic variable (column or row activity) whose dual is wrong-signed
// within the 1e-7 tolerance on a side without a bound: an Optimal answer
// that is KKT-clean at 1e-7 may then lie arbitrarily far above the true
// optimum (the M9 fuzz found y = 5.6e-10 on a row whose activity can move by
// 7e9: a 2% objective gap; native and a fresh seed find the lower point).
// A dual-tolerance property of the base engine, not of row events.
bool subTolUnboundedWrongSign(const LpModel& md, const DualSimplex& ds) {
  std::vector<double> d, y;
  ds.getColDuals(d);
  ds.getRowDuals(y);
  LpBasis b;
  ds.getBasis(b);
  for (int j = 0; j < md.num_col; ++j) {
    const LpBasisStatus st = b.col_status[size_t(j)];
    const double dj = d[size_t(j)];
    if ((st == LpBasisStatus::kLower && dj < 0 && md.col_upper[size_t(j)] == inf) ||
        (st == LpBasisStatus::kUpper && dj > 0 && md.col_lower[size_t(j)] == -inf))
      return true;
  }
  for (int i = 0; i < md.num_row; ++i) {
    const LpBasisStatus st = b.row_status[size_t(i)];
    const double yi = y[size_t(i)];
    if ((st == LpBasisStatus::kLower && yi < 0 && md.row_upper[size_t(i)] == inf) ||
        (st == LpBasisStatus::kUpper && yi > 0 && md.row_lower[size_t(i)] == -inf))
      return true;
  }
  return false;
}

// Weak-duality attribution: for the fresh seed's duals (y, d), exact
// and complementary at its optimum x_f, c^T x >= c^T x_f - sum_i |y_i|
// viol_i(A x) - sum_j |d_j| viol_j(x) for any x.  The return value is that
// price of ours' (within-tolerance) bound violations: ours below the fresh
// optimum by at most this much is a primal-tolerance outcome of ours (seed 7
// trial 300: a basic fixed column 9.1e-9 off its value, priced ~9.4e3).
double pricedViolations(const LpModel& md, const DualSimplex& ours, const DualSimplex& fresh) {
  std::vector<double> x, y, d;
  ours.getColValues(x);
  fresh.getRowDuals(y);
  fresh.getColDuals(d);
  std::vector<long double> act(size_t(md.num_row), 0.0L);
  long double price = 0;
  for (int j = 0; j < md.num_col; ++j) {
    const double xj = x[size_t(j)];
    const double viol = std::max(0.0, std::max(md.col_lower[size_t(j)] - xj, xj - md.col_upper[size_t(j)]));
    price += std::fabs(d[size_t(j)]) * viol;
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
      act[size_t(md.a_index[size_t(e)])] += static_cast<long double>(md.a_value[size_t(e)]) * xj;
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double a = double(act[size_t(i)]);
    const double viol = std::max(0.0, std::max(md.row_lower[size_t(i)] - a, a - md.row_upper[size_t(i)]));
    price += std::fabs(y[size_t(i)]) * viol;
  }
  return double(price);
}

void compareFresh(const std::string& tag, const RowModel& M, DualSimplex& ds, const Result& r,
                  const EtaConfig& cfg, double cutoff, RandomStats& st, FreshCompare& fc) {
  Reference ref = referenceSolve(M.md);
  Result f;
  bool freshSubTol = false;
  double oursPriced = 0;
  {
    DualSimplex fresh;
    loadWithConfig(fresh, M.md, cfg);
    LpBasis none;
    Request q;
    q.cutoff = cutoff;
    f = fresh.solveFromBasis(none, q);
    freshSubTol = f.status == Status::kOptimal && subTolUnboundedWrongSign(M.md, fresh);
    if (f.status == Status::kOptimal && r.status == Status::kOptimal)
      oursPriced = pricedViolations(M.md, ds, fresh);
    if (std::getenv("BEERS_TEST_LP_ROW_LOG") && f.status == Status::kOptimal)
      std::printf("LOG fresh kkt %s\n", kktCheck(M.md, M.md.col_lower, M.md.col_upper, M.md.row_lower,
                                                  M.md.row_upper, fresh).str().c_str());
  }
  if (std::getenv("BEERS_TEST_LP_ROW_LOG"))
    std::printf("LOG fresh %s: ours %s %.12g fresh %s %.12g\n", tag.c_str(), statusName(r.status), r.objective,
                statusName(f.status), f.objective);
  // The row events must reproduce a fresh seed of the same model.  Where
  // ours and the fresh seed agree on an Optimal objective (1e-9) and native
  // is off by more than its tolerance, the referee for the native check is
  // the fresh seed: a Beers-LP-vs-native tolerance case of that LP, not a row
  // event (both Beers LP answers are KKT-verified by checkResult).
  if (r.status == Status::kOptimal && f.status == Status::kOptimal &&
      ref.status == HighsModelStatus::kOptimal &&
      std::fabs(r.objective - f.objective) <= 1e-9 * std::max(1.0, std::fabs(f.objective)) &&
      std::fabs(ref.objective - f.objective) > 1e-7 * std::max(1.0, std::fabs(ref.objective))) {
    ++fc.nativeOnly;
    ref.objective = f.objective;
  }
  // Ours above native and the fresh seed beyond tolerance level with a
  // sub-tolerance wrong sign on an unbounded side: a dual-tolerance outcome
  // (see subTolUnboundedWrongSign); the KKT check of checkResult still runs.
  bool unboundedTol = false;
  if (r.status == Status::kOptimal && ref.status == HighsModelStatus::kOptimal &&
      r.objective - ref.objective > 1e-6 * std::max(1.0, std::fabs(ref.objective)) &&
      subTolUnboundedWrongSign(M.md, ds)) {
    unboundedTol = true;
    ++fc.unboundedTolerance;
    ref.objective = r.objective;
  }
  checkResult(tag, M.md, ds, r, ref, cutoff, st);
  if (r.status == Status::kUnreliable || f.status == Status::kUnreliable || unboundedTol) return;
  ++fc.compared;
  auto prunes = [&](const Result& x) {
    return x.status == Status::kCutoff || x.status == Status::kInfeasible ||
           (x.status == Status::kOptimal && x.objective > cutoff);
  };
  if (r.status == Status::kOptimal && f.status == Status::kOptimal) {
    ++fc.optimal;
    // Both are verified optima (KKT at 1e-7, checkResult): equal within
    // 1e-9, else at tolerance level (1e-6 relative, as against native).
    // A fresh seed off native by more than its tolerance while ours agrees
    // with native is the fresh seed's tolerance case of that LP.
    const double diff = std::fabs(r.objective - f.objective), scale = std::max(1.0, std::fabs(f.objective));
    const bool oursNative = ref.status == HighsModelStatus::kOptimal &&
                            std::fabs(r.objective - ref.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective));
    // Ours below the fresh seed beyond that, with the fresh seed's
    // dual wrong-signed within tolerance on an unbounded side (the
    // subTolUnboundedWrongSign case on the fresh side; seed 13 trial 451:
    // y = 3.4e-10 on a row free to fall, 1.3e-6 relative): the fresh seed's
    // dual-tolerance outcome, ours KKT-verified by checkResult.
    // Ours below the fresh seed by no more than the fresh duals' price of
    // ours' within-tolerance violations (pricedViolations): ours' primal-
    // tolerance outcome, not a row-event error.
    const bool freshTol = r.objective < f.objective && freshSubTol;
    const bool primalTol =
        r.objective < f.objective && f.objective - r.objective <= 1.01 * oursPriced + 1e-9 * scale;
    if (diff > 1e-9 * scale) {
      ++fc.toleranceLevel;
      if (diff > 1e-6 * scale && !oursNative && freshTol)
        ++fc.freshUnboundedTolerance;
      else if (diff > 1e-6 * scale && !oursNative && primalTol)
        ++fc.primalTolerance;
      else
        check(diff <= 1e-6 * scale || oursNative,
              tag + " vs fresh seed: " + fmt(r.objective) + " vs " + fmt(f.objective));
    }
  } else if (!(r.status == f.status || (prunes(r) && prunes(f)))) {
    // A certified Infeasible / Cutoff (checkResult verified its Farkas ray
    // or L(y) independently) against a fresh Optimal is a tolerance edge
    // (the fresh seed's point is feasible within tolP only), as against
    // native (RandomStats::nativeContradicted).
    // Either side certified: ours by checkResult (Farkas ray / L(y)), or
    // the fresh seed's Infeasible (its Farkas check) against our KKT point
    // feasible within 1e-7: a tolerance edge between the two contracts.
    const bool certified = r.status == Status::kInfeasible || r.status == Status::kCutoff ||
                           (r.status == Status::kOptimal && f.status == Status::kInfeasible);
    // Ours Optimal (KKT-verified) and native Optimal at the same objective:
    // the fresh seed's tolerance case.
    const bool oursNative = r.status == Status::kOptimal && ref.status == HighsModelStatus::kOptimal &&
                            std::fabs(r.objective - ref.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective));
    if (certified)
      ++fc.certifiedDisagreements;
    else if (oursNative)
      ++fc.freshOnly;
    else
      check(false, tag + " vs fresh seed: " + statusName(r.status) + " vs " + statusName(f.status));
  }
}

// Tableau columns of a few structurals by basic variable (original units).
std::map<int, double> tableauByVar(DualSimplex& ds, int j) {
  std::map<int, double> out;
  const int m = ds.numRow();
  std::vector<double> col(static_cast<size_t>(m));
  if (!ds.basisTableauColumn(j, col.data())) return out;
  for (int r = 0; r < m; ++r) out[ds.basicHeader()[size_t(r)]] = col[size_t(r)];
  return out;
}

struct RowEventStats {
  int appends = 0, deletes = 0, activeDeletes = 0, reconciles = 0, bitwise = 0, compactions = 0;
  int weightChecks = 0, activityChecks = 0;
};

// G5 tests 1-5 on one random LP in one eta mode.
void rowEventTrial(std::mt19937& rng, const EtaConfig& cfg, const std::string& tag, RandomStats& st,
                   FreshCompare& fc, RowEventStats& rs) {
  std::uniform_real_distribution<double> U(0, 1);
  const int m = 3 + int(U(rng) * 30), n = 3 + int(U(rng) * 40);
  RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.3, false);
  RowModel M{R.A, R.md};
  DualSimplex ds;
  loadWithConfig(ds, M.md, cfg);
  Request req;
  LpBasis none;
  Result r = ds.solveFromBasis(none, req);
  if (r.status != Status::kOptimal) return;
  const std::vector<double> cl0 = M.md.col_lower, cu0 = M.md.col_upper;
  // Some warm rounds: etas on the factor before the row events.
  for (int k = 0; k < 3; ++k) {
    Edits ed = randomEdits(rng, M.md, ds, cl0, cu0);
    r = ds.solve(ed, req);
    if (r.status == Status::kUnreliable) return;
  }
  if (r.status != Status::kOptimal) {
    // back to a feasible point: release everything
    M.md.col_lower = cl0;
    M.md.col_upper = cu0;
    r = ds.solve(fullEdits(M.md), req);
    if (r.status != Status::kOptimal) return;
  }
  Checkpoint cp0;
  ds.checkpoint(cp0);
  const LpModel md0 = M.md;
  // ---- 1. append ----
  const int m0 = ds.numRow();
  const int k = 1 + int(U(rng) * 5);
  appendCuts(rng, M, ds, k);
  ++rs.appends;
  check(ds.numRow() == m0 + k, tag + " rows after append");
  {
    std::vector<double> x, srow;
    ds.getColValues(x);
    ds.getRowValues(srow);
    for (int i = m0; i < m0 + k; ++i) {
      double act = 0;
      for (int j = 0; j < n; ++j) act += M.A.at(i, j) * x[size_t(j)];
      check(std::fabs(act - srow[size_t(i)]) <= 1e-9 * (1 + std::fabs(act)),
            tag + " appended slack value " + fmt(srow[size_t(i)]) + " activity " + fmt(act));
      ++rs.activityChecks;
    }
    for (int i = m0; i < m0 + k; ++i) {
      const int p = ds.state().pos[size_t(n + i)];
      const double w = ds.state().w[size_t(p)], ex = exactWeight(ds, p);
      check(p >= m0 && std::fabs(w - ex) <= 1e-10 * ex,
            tag + " appended row weight " + fmt(w) + " exact " + fmt(ex));
      ++rs.weightChecks;
    }
  }
  // Bitwise truncation with block rows: checkpoint, edits, restore.
  Checkpoint cp1;
  ds.checkpoint(cp1);
  const LpModel md1 = M.md;
  const int probe = int(U(rng) * n);
  const std::map<int, double> col1 = tableauByVar(ds, probe);
  r = ds.solve(Edits(), req);
  compareFresh(tag + " after append", M, ds, r, cfg, inf, st, fc);
  if (r.status == Status::kUnreliable) return;
  for (int k2 = 0; k2 < 2; ++k2) {
    Edits ed = randomEdits(rng, M.md, ds, cl0, cu0);
    if (ds.solve(ed, req).status == Status::kUnreliable) break;
  }
  check(ds.activate(cp1), tag + " activate block checkpoint");
  check(statesEqual(ds.state(), expanded(ds, cp1)), tag + " block checkpoint restored bitwise");
  check(tableauByVar(ds, probe) == col1, tag + " block checkpoint: tableau column bitwise");
  ++rs.bitwise;
  M.md = md1;
  r = ds.solve(fullEdits(M.md), req);
  compareFresh(tag + " block restore", M, ds, r, cfg, inf, st, fc);
  if (r.status == Status::kUnreliable) return;
  // ---- 2./3. deletes (basic, then active) ----
  bool ok = true;
  const int kb = deleteSome(rng, M, ds, false, 1 + int(U(rng) * 3), &ok);
  if (kb) {
    ++rs.deletes;
    check(ok && ds.state().valid, tag + " basic delete keeps the state");
    check(ds.numRow() == M.A.m, tag + " rows after delete");
    r = ds.solve(Edits(), req);
    compareFresh(tag + " after basic delete", M, ds, r, cfg, inf, st, fc);
    if (r.status == Status::kUnreliable) return;
  }
  // Ghost checkpoint (deleted rows still in the epoch): bitwise restore.
  Checkpoint cp2;
  ds.checkpoint(cp2);
  const LpModel md2 = M.md;
  const std::map<int, double> col2 = tableauByVar(ds, probe);
  const int ka = deleteSome(rng, M, ds, true, 1 + int(U(rng) * 2), &ok);
  if (ka) {
    ++rs.activeDeletes;
    if (ok) {
      r = ds.solve(Edits(), req);
      compareFresh(tag + " after active delete", M, ds, r, cfg, inf, st, fc);
      if (r.status == Status::kUnreliable) return;
    }
  }
  // Reconciling restore across the active delete (cp2 has the rows).
  if (ka && ok) {
    check(ds.activate(cp2), tag + " activate across an active delete");
    r = ds.solve(fullEdits(M.md), req);
    compareFresh(tag + " reconcile (active delete)", M, ds, r, cfg, inf, st, fc);
    ++rs.reconciles;
    if (r.status == Status::kUnreliable) return;
  } else if (!ka) {
    check(ds.activate(cp2), tag + " activate ghost checkpoint");
    check(statesEqual(ds.state(), expanded(ds, cp2)), tag + " ghost checkpoint restored bitwise");
    check(tableauByVar(ds, probe) == col2, tag + " ghost checkpoint: tableau column bitwise");
    ++rs.bitwise;
    M.md = md2;
  }
  // ---- 4. reconcile the pre-append checkpoint onto the current rows ----
  check(ds.activate(cp0), tag + " activate pre-append checkpoint");
  check(ds.numRow() == M.A.m && ds.state().m == M.A.m, tag + " reconciled row count");
  r = ds.solve(fullEdits(M.md), req);
  compareFresh(tag + " reconcile pre-append", M, ds, r, cfg, inf, st, fc);
  ++rs.reconciles;
  if (r.status == Status::kUnreliable) return;
  // ---- 5. compaction refactor: tableau columns before and after agree ----
  appendCuts(rng, M, ds, 1 + int(U(rng) * 2));
  deleteSome(rng, M, ds, false, 1);
  if (ds.factor().epoch().lpv.version() != ds.layoutVersion()) {
    const std::map<int, double> before = tableauByVar(ds, probe);
    LpBasis b;
    ds.getBasis(b);
    check(ds.installBasis(b, WeightMode::kExact), tag + " compaction refactor");
    check(ds.factor().epoch().lpv.version() == ds.layoutVersion(), tag + " refactor compacts the epoch");
    check(ds.checkEligible(), tag + " eligible partition after compaction");
    const std::map<int, double> after = tableauByVar(ds, probe);
    bool same = before.size() == after.size();
    for (const auto& kv : before) {
      auto it = after.find(kv.first);
      if (it == after.end() || std::fabs(it->second - kv.second) > 1e-12 * (1 + std::fabs(kv.second))) same = false;
    }
    check(same, tag + " tableau column before/after compaction");
    ++rs.compactions;
    r = ds.solve(fullEdits(M.md), req);
    compareFresh(tag + " after compaction", M, ds, r, cfg, inf, st, fc);
  }
}

// G5 test 6: random interleavings of appends, deletes (basic and active),
// bound edits, checkpoints, restores (same and foreign row sets) and
// refactors; every solve is certified and compared with a fresh seed.
void rowEventFuzzTrial(std::mt19937& rng, const EtaConfig& cfg, const std::string& tag, RandomStats& st,
                       FreshCompare& fc, RowEventStats& rs) {
  std::uniform_real_distribution<double> U(0, 1);
  const int m = 3 + int(U(rng) * 25), n = 3 + int(U(rng) * 35);
  RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.3, U(rng) < 0.2);
  RowModel M{R.A, R.md};
  DualSimplex ds;
  loadWithConfig(ds, M.md, cfg);
  // Compaction refactors after deletes (G2 trigger) in 30% of the trials
  // (BEERS_TEST_LP_ROW_NO_GHOST_DRAW: none, and the random sequence of the runs
  // before the trigger existed).
  static const bool noDraw = std::getenv("BEERS_TEST_LP_ROW_NO_GHOST_DRAW") != nullptr;
  if (!noDraw && U(rng) < 0.3) ds.config().ghostRefactorMin = 0;
  Request req;
  LpBasis none;
  Result r = ds.solveFromBasis(none, req);
  if (r.status == Status::kUnreliable) return;
  const std::vector<double> cl0 = M.md.col_lower, cu0 = M.md.col_upper;
  struct Saved {
    Checkpoint cp;
    LpModel md;
  };
  std::vector<std::unique_ptr<Saved>> saved;
  static const char* logTag = std::getenv("BEERS_TEST_LP_ROW_LOG");
  const bool log = logTag && tag.find(logTag) != std::string::npos;
  auto rowResidual = [&]() {
    std::vector<double> x, sr;
    ds.getColValues(x);
    ds.getRowValues(sr);
    double worst = 0;
    for (int i = 0; i < M.A.m; ++i) {
      double act = 0;
      for (int j = 0; j < M.A.n; ++j) act += M.A.at(i, j) * x[size_t(j)];
      worst = std::max(worst, std::fabs(act - sr[size_t(i)]) / (1 + std::fabs(act)));
    }
    return worst;
  };
  auto basisError = [&]() {
    double worst = 0;
    const int mm = ds.numRow();
    std::vector<double> col(static_cast<size_t>(mm));
    for (int r = 0; r < mm; ++r) {
      const int v = ds.basicHeader()[size_t(r)];
      if (v >= M.A.n) continue;
      if (!ds.basisTableauColumn(v, col.data())) return -1.0;
      for (int k = 0; k < mm; ++k) worst = std::max(worst, std::fabs(col[size_t(k)] - (k == r ? 1.0 : 0.0)));
    }
    return worst;
  };
  // Internal consistency (log mode): nonbasic values at the bound their
  // status names, internal bounds equal to the model's.
  auto stateCheck = [&]() {
    const DualState& st = ds.state();
    const LpData& lp = ds.data();
    const int n = M.A.n, mm = ds.numRow();
    int bad = 0;
    for (int v = 0; v < n + mm; ++v) {
      const double sc = lp.positionScale(v);
      const double lo = st.lower[size_t(v)] * sc, up = st.upper[size_t(v)] * sc;
      const double mlo = v < n ? M.md.col_lower[size_t(v)] : M.md.row_lower[size_t(v - n)];
      const double mup = v < n ? M.md.col_upper[size_t(v)] : M.md.row_upper[size_t(v - n)];
      auto same = [](double a, double b) { return a == b || std::fabs(a - b) <= 1e-9 * (1 + std::fabs(b)); };
      if (!same(lo, mlo) || !same(up, mup)) {
        if (bad++ < 4) std::printf("LOG bound v=%d engine [%g,%g] model [%g,%g]\n", v, lo, up, mlo, mup);
      }
      const uint8_t s0 = st.status[size_t(v)];
      const double x = st.x[size_t(v)];
      if ((s0 == kVarLower && x != st.lower[size_t(v)]) || (s0 == kVarUpper && x != st.upper[size_t(v)])) {
        if (bad++ < 8) std::printf("LOG status v=%d st=%d x=%g lo=%g up=%g\n", v, int(s0), x, st.lower[size_t(v)], st.upper[size_t(v)]);
      }
    }
    return bad;
  };
  for (int step = 0; step < 14; ++step) {
    const double e = U(rng);
    const std::string stag = tag + " step " + std::to_string(step);
    if (log) std::printf("LOG basis error %.3g state issues %d\n", ds.state().valid ? basisError() : -2.0,
                         ds.state().valid ? stateCheck() : -1);
    if (log)
      std::printf("LOG %s e=%.3f valid=%d m=%d t=%d block=%d ghosts=%d resid=%.3g\n", stag.c_str(), e,
                  int(ds.state().valid), ds.numRow(), ds.factor().numUpdates(),
                  ds.state().valid ? const_cast<BasisFactor&>(ds.factor()).blockRows() : -1,
                  ds.state().valid ? const_cast<BasisFactor&>(ds.factor()).ghostRows() : -1,
                  ds.state().valid ? rowResidual() : -1.0);
    if (!ds.state().valid) {
      r = ds.solveFromBasis(none, req);
      if (r.status == Status::kUnreliable) return;
      continue;
    }
    if (e < 0.2) {
      appendCuts(rng, M, ds, 1 + int(U(rng) * 4));
      ++rs.appends;
    } else if (e < 0.32) {
      if (deleteSome(rng, M, ds, false, 1 + int(U(rng) * 3))) ++rs.deletes;
    } else if (e < 0.42) {
      bool ok = true;
      if (deleteSome(rng, M, ds, true, 1 + int(U(rng) * 2), &ok)) ++rs.activeDeletes;
      if (!ok) continue;
    } else if (e < 0.55) {
      saved.emplace_back(new Saved);
      ds.checkpoint(saved.back()->cp);
      // The checkpoint's bound / cost lists are kept incrementally
      // across row events; the expansion must be the live state.
      if (ds.state().valid)
        check(statesEqual(ds.state(), expanded(ds, saved.back()->cp)), stag + " checkpoint round trip");
      saved.back()->md = M.md;
      continue;
    } else if (e < 0.68 && !saved.empty()) {
      const size_t pick = size_t(U(rng) * saved.size());
      Saved& sv = *saved[pick];
      const bool sameRows = sv.cp.lp.sameRows(ds.liveLp());
      if (log)
        std::printf("LOG restore pick=%zu of %zu sameRows=%d cp.m=%d shifted=%zu\n", pick, saved.size(), int(sameRows),
                    sv.cp.state.m, sv.cp.state.shifted.size());
      check(ds.activate(sv.cp), stag + " activate");
      if (sameRows) {
        check(statesEqual(ds.state(), expanded(ds, sv.cp)), stag + " restore bitwise");
        ++rs.bitwise;
      } else {
        ++rs.reconciles;
      }
      r = ds.solve(fullEdits(M.md), req);
      compareFresh(stag + " restore", M, ds, r, cfg, inf, st, fc);
      continue;
    } else if (e < 0.75) {
      LpBasis b;
      ds.getBasis(b);
      check(ds.installBasis(b, WeightMode::kExact), stag + " refactor");
      ++rs.compactions;
    } else {
      Edits ed = randomEdits(rng, M.md, ds, cl0, cu0);
      Request q = req;
      if (U(rng) < 0.2) q.cutoff = -1e3 * U(rng);
      r = ds.solve(ed, q);
      compareFresh(stag + " edit", M, ds, r, cfg, q.cutoff, st, fc);
      continue;
    }
    check(ds.numRow() == M.A.m, stag + " row count");
    r = ds.solve(Edits(), req);
    compareFresh(stag, M, ds, r, cfg, inf, st, fc);
  }
}

// An active-row deletion deliberately changes the basis and resets its
// leaving variable to a bound.  The required primal reconstruction must not
// classify this algebraic displacement as accumulated numerical drift.
void testRestoreActiveDeleteDrift() {
  for (bool inject : {false, true}) {
    Dense A{2, 1, {1.0, 1.0}};
    LpModel md = toModel(A, {-1.0}, {0.0}, {1.0}, {-inf, -inf}, {0.5, 0.75});
    DualSimplex ds;
    check(ds.load(md), "restore-active-delete load");
    Request req;
    LpBasis none;
    check(ds.solveFromBasis(none, req).status == Status::kOptimal,
          "restore-active-delete initial optimal");
    check(ds.state().status[size_t(1)] != kVarBasic,
          "restore-active-delete deleted row active in checkpoint");
    Checkpoint cp;
    ds.checkpoint(cp);
    const uint8_t del[] = {1, 0};
    check(ds.deleteRows(del), "restore-active-delete live row deletion");
    // Test-only corruption of a retained basic value: reconstruction must
    // still measure genuine drift; production sticky policy is untouched.
    if (inject) cp.state.x[size_t(2)] += 0.125;
    ds.resetCounters();
    check(ds.activate(cp), "restore-active-delete supported reconcile");
    check(ds.counters().reconciles == 1 && ds.counters().reconcileActive == 1,
          "restore-active-delete reconcile path exercised");
    std::vector<double> x, rows;
    ds.getColValues(x);
    ds.getRowValues(rows);
    const double residual = std::fabs(x[0] - rows[0]);
    check(x.size() == 1 && rows.size() == 1 && residual < 1e-12,
          "restore-active-delete immediate primal equation");
    const double drift = ds.counters().maxDrift;
    check(inject ? drift > 0.01 : drift < 1e-12,
          inject ? "restore-active-delete genuine drift measured"
                 : "restore-active-delete expected displacement is not numerical drift");
    check(ds.solve(Edits(), req).status == Status::kOptimal,
          "restore-active-delete final optimal");
    ds.getColValues(x);
    check(x.size() == 1 && std::fabs(x[0] - 0.75) < 1e-12,
          "restore-active-delete independent known optimum");
    const auto fresh = ds.counters().freshChecks;
    for (int repeat = 0; repeat < 2; ++repeat)
      check(ds.solve(Edits(), req).status == Status::kOptimal,
            "restore-active-delete repeated optimum");
    std::cout << "restore-active-delete inject=" << inject << " residual=" << residual
              << " drift=" << drift << " repeated_fresh=" << ds.counters().freshChecks - fresh << '\n';
  }
}

void testRowEvents() {
  testRestoreActiveDeleteDrift();
  const bool fuzz = std::getenv("BEERS_TEST_LP_FUZZ") != nullptr;
  int trials = fuzz ? 1000 : 60;
  if (const char* t = std::getenv("BEERS_TEST_LP_FUZZ_TRIALS")) trials = std::atoi(t);
  std::vector<uint32_t> seeds = {1};
  if (fuzz) seeds = {1, 2, 3, 4, 5, 6};
  if (const char* sl = std::getenv("BEERS_TEST_LP_FUZZ_SEEDS")) {
    seeds.clear();
    std::stringstream ss(sl);
    std::string it;
    while (std::getline(ss, it, ',')) seeds.push_back(uint32_t(std::atoi(it.c_str())));
  }
  const char* only = std::getenv("BEERS_TEST_LP_ROW_CONFIGS");
  for (const EtaConfig& cfg : kEtaConfigs) {
    if (only && std::string(only).find(cfg.name) == std::string::npos) continue;
    RandomStats st;
    FreshCompare fc;
    RowEventStats rs;
    const int before = g_failures;
    for (uint32_t seed : seeds) {
      std::mt19937 rng(31000u + seed * 7u + uint32_t(cfg.compact) * 101u + uint32_t(cfg.ft == FtMode::kOn ? 'n' : 'f'));
      const int nTests = fuzz ? trials / 4 : trials / 2;
      for (int t = 0; t < nTests; ++t)
        rowEventTrial(rng, cfg, std::string("rows ") + cfg.name + " seed " + std::to_string(seed) + " trial " +
                                    std::to_string(t), st, fc, rs);
      for (int t = 0; t < trials - nTests; ++t)
        rowEventFuzzTrial(rng, cfg, std::string("rowfuzz ") + cfg.name + " seed " + std::to_string(seed) +
                                        " trial " + std::to_string(t), st, fc, rs);
    }
    std::cout << "row events " << cfg.name << ": appends=" << rs.appends << " deletes=" << rs.deletes
              << " active=" << rs.activeDeletes << " reconciles=" << rs.reconciles << " bitwise=" << rs.bitwise
              << " compactions=" << rs.compactions << " weight_checks=" << rs.weightChecks
              << " fresh=" << fc.compared << " (optimal " << fc.optimal << ", certified disagreements "
              << fc.certifiedDisagreements << ", tolerance level " << fc.toleranceLevel << ", native-only "
              << fc.nativeOnly << ", unbounded-side tolerance " << fc.unboundedTolerance << " (fresh side "
              << fc.freshUnboundedTolerance << "), primal-tolerance " << fc.primalTolerance << ", fresh-only "
              << fc.freshOnly
              << ") solves=" << st.solves
              << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " cutoff=" << st.cutoffs
              << " unreliable=" << st.unreliable << " failures=" << g_failures - before << '\n';
  }
}


// ---- column and coefficient edits ----------------------------------------------

// Model edits on the column-wise LpModel.
void appendColumn(LpModel& md, double cost, double lo, double up, const std::vector<std::pair<int, double>>& entries) {
  for (const auto& e : entries) {
    md.a_index.push_back(e.first);
    md.a_value.push_back(e.second);
  }
  md.a_start.push_back(LpIndex(md.a_index.size()));
  md.col_cost.push_back(cost);
  md.col_lower.push_back(lo);
  md.col_upper.push_back(up);
  ++md.num_col;
}

void deleteColumns(LpModel& md, const std::vector<uint8_t>& del) {
  LpModel out = md;
  out.num_col = 0;
  out.col_cost.clear();
  out.col_lower.clear();
  out.col_upper.clear();
  out.a_start.assign(1, 0);
  out.a_index.clear();
  out.a_value.clear();
  for (int j = 0; j < md.num_col; ++j) {
    if (del[size_t(j)]) continue;
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
      out.a_index.push_back(md.a_index[size_t(e)]);
      out.a_value.push_back(md.a_value[size_t(e)]);
    }
    out.a_start.push_back(LpIndex(out.a_index.size()));
    out.col_cost.push_back(md.col_cost[size_t(j)]);
    out.col_lower.push_back(md.col_lower[size_t(j)]);
    out.col_upper.push_back(md.col_upper[size_t(j)]);
    ++out.num_col;
  }
  md = std::move(out);
}

// a_ij = v (v = 0 removes the entry).
void setCoefficient(LpModel& md, int i, int j, double v) {
  LpModel out = md;
  out.a_start.assign(1, 0);
  out.a_index.clear();
  out.a_value.clear();
  for (int k = 0; k < md.num_col; ++k) {
    bool placed = k != j;
    for (LpIndex e = md.a_start[size_t(k)]; e < md.a_start[size_t(k) + 1]; ++e) {
      const int r = md.a_index[size_t(e)];
      if (k == j && !placed && r >= i) {
        if (v != 0) {
          out.a_index.push_back(i);
          out.a_value.push_back(v);
        }
        placed = true;
        if (r == i) continue;
      }
      out.a_index.push_back(r);
      out.a_value.push_back(md.a_value[size_t(e)]);
    }
    if (!placed && v != 0) {
      out.a_index.push_back(i);
      out.a_value.push_back(v);
    }
    out.a_start.push_back(LpIndex(out.a_index.size()));
  }
  md = std::move(out);
}

// A column of a random LP's kinds that keeps the LP bounded: boxed (also at
// a nonzero lower bound), lower-bounded with a nonnegative cost, or free
// with a zero cost.
void randomColumn(std::mt19937& rng, LpModel& md, bool degenerate) {
  std::uniform_real_distribution<double> U(0, 1);
  std::vector<std::pair<int, double>> entries;
  for (int i = 0; i < md.num_row; ++i)
    if (U(rng) < 0.4) entries.push_back({i, std::round(U(rng) * 20 - 10)});
  entries.erase(std::remove_if(entries.begin(), entries.end(), [](const std::pair<int, double>& e) { return e.second == 0; }),
                entries.end());
  if (entries.empty()) entries.push_back({int(U(rng) * md.num_row), 1.0});
  double c = degenerate && U(rng) < 0.6 ? 0.0 : std::round(U(rng) * 20 - 10);
  const double kind = U(rng);
  double lo = 0, up = std::ceil(U(rng) * 5);
  if (kind < 0.25) {
    lo = 1;
    up = 1 + std::ceil(U(rng) * 4);
  } else if (kind < 0.45) {
    up = inf;
    c = std::fabs(c);
  } else if (kind < 0.55) {
    lo = -inf;
    up = inf;
    c = 0;
  }
  appendColumn(md, c, lo, up, entries);
}

// The engine side of the node route's column and coefficient events
// (BeersLpRoute::carryBasis): the basis of a solved state is carried onto
// the edited model (appended columns nonbasic at a bound, deleted basic
// columns' positions given to the logicals replacementLogicals names, the
// basis unchanged for a changed coefficient), and an engine loaded with
// the edited model starts from it with kPrimalIfFeasible, as the route's
// first solve after an event does.  Each answer must agree with a cold
// engine solve of the edited model and with the native solver.  A single
// basic column deleted and repaired on the live factor must install
// without a singular column.  Random LPs, every other one degenerate (most
// costs zero, duplicated columns), rounds of one to four mixed edits.
struct ColumnEditStats {
  int64_t rounds = 0, appends = 0, deletes = 0, basicDeletes = 0, repairs = 0, fills = 0, coefficients = 0;
  int64_t singleRepairs = 0, optimal = 0, infeasible = 0, primalEntries = 0, unreliable = 0;
};

void columnEditTrial(std::mt19937& rng, const std::string& tag, ColumnEditStats& st) {
  std::uniform_real_distribution<double> U(0, 1);
  const bool degenerate = U(rng) < 0.5;
  const int m = 3 + int(U(rng) * 10), n = m + int(U(rng) * (m + 4));
  RandomLp R = makeRandom(rng, m, n, 0.45, false);
  LpModel md = R.md;
  if (degenerate) {
    for (int j = 0; j < md.num_col; ++j)
      if (U(rng) < 0.6) md.col_cost[size_t(j)] = 0;
    for (int k = 0; k < 2; ++k) {
      const int j = int(U(rng) * md.num_col);
      std::vector<std::pair<int, double>> entries;
      for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
        entries.push_back({md.a_index[size_t(e)], md.a_value[size_t(e)]});
      appendColumn(md, md.col_cost[size_t(j)], md.col_lower[size_t(j)], md.col_upper[size_t(j)], entries);
    }
  }
  std::unique_ptr<DualSimplex> ds(new DualSimplex());
  std::string why;
  check(ds->load(md, &why), tag + ": load " + why);
  Result r = ds->solveFromBasis(LpBasis(), Request());
  for (int round = 0; round < 8; ++round) {
    if (!ds->hasState()) return;
    const std::string rt = tag + " round " + std::to_string(round);
    LpBasis basis;
    ds->getBasis(basis);
    const int edits = 1 + int(U(rng) * 4);
    bool liveFactor = true;  // the model is the one ds solved
    bool singleRepair = false;
    for (int e = 0; e < edits; ++e) {
      const double kind = U(rng);
      if (kind < 0.35) {
        const int k = 1 + int(U(rng) * 3);
        for (int a = 0; a < k; ++a) {
          randomColumn(rng, md, degenerate);
          const double lo = md.col_lower.back(), up = md.col_upper.back();
          basis.col_status.push_back(std::isfinite(lo)   ? LpBasisStatus::kLower
                                     : std::isfinite(up) ? LpBasisStatus::kUpper
                                                         : LpBasisStatus::kZero);
        }
        ++st.appends;
      } else if (kind < 0.7 && md.num_col > 2) {
        std::vector<uint8_t> del(size_t(md.num_col), 0);
        std::vector<int32_t> basic;
        // One column, basic when there is one (two thirds of the deletes),
        // sometimes a second one.
        int j = int(U(rng) * md.num_col);
        if (U(rng) < 0.67)
          for (int t = 0; t < md.num_col; ++t)
            if (basis.col_status[size_t((j + t) % md.num_col)] == LpBasisStatus::kBasic) {
              j = (j + t) % md.num_col;
              break;
            }
        del[size_t(j)] = 1;
        if (U(rng) < 0.3) del[size_t(int(U(rng) * md.num_col))] = 1;
        for (int t = 0; t < md.num_col; ++t)
          if (del[size_t(t)] && basis.col_status[size_t(t)] == LpBasisStatus::kBasic) basic.push_back(t);
        int missing = int(basic.size());
        if (liveFactor && !basic.empty()) {
          std::vector<int32_t> rows(basic.size(), -1);
          check(ds->replacementLogicals(basic.data(), int(basic.size()), rows.data()), rt + ": replacement logicals");
          for (int32_t i : rows)
            if (i >= 0) {
              check(basis.row_status[size_t(i)] != LpBasisStatus::kBasic, rt + ": replacement logical is nonbasic");
              basis.row_status[size_t(i)] = LpBasisStatus::kBasic;
              ++st.repairs;
              --missing;
            }
          singleRepair = basic.size() == 1 && missing == 0 && edits == 1;
        }
        for (int i = 0; i < md.num_row && missing > 0; ++i)
          if (basis.row_status[size_t(i)] != LpBasisStatus::kBasic) {
            basis.row_status[size_t(i)] = LpBasisStatus::kBasic;
            ++st.fills;
            --missing;
          }
        size_t next = 0;
        for (size_t t = 0; t < del.size(); ++t)
          if (!del[t]) basis.col_status[next++] = basis.col_status[t];
        basis.col_status.resize(next);
        deleteColumns(md, del);
        ++st.deletes;
        st.basicDeletes += int64_t(basic.size());
      } else {
        const int i = int(U(rng) * md.num_row);
        int j = int(U(rng) * md.num_col);
        if (U(rng) < 0.5)
          for (int t = 0; t < md.num_col; ++t)
            if (basis.col_status[size_t((j + t) % md.num_col)] == LpBasisStatus::kBasic) {
              j = (j + t) % md.num_col;
              break;
            }
        const double v = U(rng) < 0.15 ? 0.0 : std::round(U(rng) * 20 - 10);
        setCoefficient(md, i, j, v);
        ++st.coefficients;
      }
      liveFactor = false;
    }
    ++st.rounds;
    std::unique_ptr<DualSimplex> next(new DualSimplex());
    check(next->load(md, &why), rt + ": load edited " + why);
    if (singleRepair) {
      // The repaired basis installs as it is: no column was singular.
      DualSimplex probe;
      check(probe.load(md, &why), rt + ": load probe");
      if (probe.installBasis(basis, WeightMode::kExactIfSmall)) {
        LpBasis got;
        probe.getBasis(got);
        bool same = true;
        for (int j = 0; j < md.num_col; ++j)
          same = same && (got.col_status[size_t(j)] == LpBasisStatus::kBasic) ==
                             (basis.col_status[size_t(j)] == LpBasisStatus::kBasic);
        for (int i = 0; i < md.num_row; ++i)
          same = same && (got.row_status[size_t(i)] == LpBasisStatus::kBasic) ==
                             (basis.row_status[size_t(i)] == LpBasisStatus::kBasic);
        check(same, rt + ": repaired basis installs without a replacement");
        ++st.singleRepairs;
      } else {
        check(false, rt + ": repaired basis did not factor");
      }
    }
    Request req;
    req.method = Method::kPrimalIfFeasible;
    const int64_t primal0 = next->counters().primalEntries;
    r = next->solveFromBasis(basis, req);
    st.primalEntries += next->counters().primalEntries - primal0;
    DualSimplex fresh;
    check(fresh.load(md, &why), rt + ": load fresh");
    const Result f = fresh.solveFromBasis(LpBasis(), Request());
    const Reference ref = referenceSolve(md);
    if (r.status == Status::kUnreliable || f.status == Status::kUnreliable) {
      ++st.unreliable;
      check(r.status == f.status || r.status == Status::kUnreliable || f.status == Status::kUnreliable,
            rt + ": status " + statusName(r.status) + " vs fresh " + statusName(f.status));
    } else {
      check(r.status == f.status, rt + ": status " + statusName(r.status) + " vs fresh " + statusName(f.status));
    }
    if (r.status == Status::kOptimal) {
      ++st.optimal;
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, *next);
      check(k.ok(), rt + ": kkt " + k.str());
      if (f.status == Status::kOptimal)
        check(std::fabs(r.objective - f.objective) <= 1e-7 * (1 + std::fabs(f.objective)),
              rt + ": objective " + fmt(r.objective) + " vs fresh " + fmt(f.objective));
      check(ref.status == HighsModelStatus::kOptimal &&
                std::fabs(r.objective - ref.objective) <= 1e-7 * (1 + std::fabs(ref.objective)),
            rt + ": objective " + fmt(r.objective) + " vs native " + fmt(ref.objective));
    } else if (r.status == Status::kInfeasible) {
      ++st.infeasible;
      check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, *next),
            rt + ": farkas certificate");
      check(ref.status != HighsModelStatus::kOptimal, rt + ": infeasible but native optimal");
    }
    ds = std::move(next);
  }
}

void testColumnEdits() {
  std::mt19937 rng(20261121);
  const int trials = std::getenv("BEERS_TEST_LP_FUZZ") ? 2000 : 200;
  ColumnEditStats st;
  const int before = g_failures;
  for (int t = 0; t < trials; ++t) columnEditTrial(rng, "cols trial " + std::to_string(t), st);
  check(st.appends > 0 && st.basicDeletes > 0 && st.repairs > 0 && st.coefficients > 0 && st.singleRepairs > 0 &&
            st.primalEntries > 0,
        "cols: every edit kind ran");
  std::cout << "column edits: rounds=" << st.rounds << " appends=" << st.appends << " deletes=" << st.deletes
            << " (basic " << st.basicDeletes << ", repairs " << st.repairs << ", fills " << st.fills
            << ", single repairs installed " << st.singleRepairs << ") coefficients=" << st.coefficients
            << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " primal_entries=" << st.primalEntries
            << " unreliable=" << st.unreliable << " failures=" << g_failures - before << '\n';
}


// Config::seed: the engine's random choices follow the caller's seed.  An
// all-ties assignment LP (every permutation optimal, costs all 1) solved
// cold by a standalone engine with the entry perturbation: seed 0 twice is
// the same solve bit for bit, every seed reaches the same optimum, and the
// seeds reach more than one vertex.
void testEngineSeed() {
  const int k = 6;
  Dense A{2 * k, k * k, std::vector<double>(size_t(2 * k * k * k), 0.0)};
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < k; ++j) {
      A.at(i, i * k + j) = 1;
      A.at(k + j, i * k + j) = 1;
    }
  LpModel md = toModel(A, std::vector<double>(size_t(k * k), 1.0), std::vector<double>(size_t(k * k), 0.0),
                       std::vector<double>(size_t(k * k), 1.0), std::vector<double>(size_t(2 * k), 1.0),
                       std::vector<double>(size_t(2 * k), 1.0));
  auto solveAt = [&](uint64_t seed, std::vector<double>& x, int64_t& iters) {
    DualSimplex ds;
    ds.config().standalone = true;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    ds.config().seed = seed;
    check(ds.load(md), "engine-seed load");
    Request req;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    check(r.status == Status::kOptimal && std::fabs(r.objective - k) < 1e-9,
          "engine-seed " + std::to_string(seed) + ": " + statusName(r.status) + " " + fmt(r.objective));
    ds.getColValues(x);
    iters = r.iterations;
  };
  std::vector<double> x0, x0b;
  int64_t i0 = 0, i0b = 0;
  solveAt(0, x0, i0);
  solveAt(0, x0b, i0b);
  check(x0 == x0b && i0 == i0b, "engine-seed: seed 0 not reproducible");
  int distinct = 0;
  for (uint64_t seed = 1; seed <= 8; ++seed) {
    std::vector<double> x;
    int64_t it = 0;
    solveAt(seed, x, it);
    if (x != x0) ++distinct;
  }
  check(distinct > 0, "engine-seed: seeds 1-8 all reach seed 0's vertex");
  std::cout << "engine-seed: seeds 1-8 at another vertex than seed 0: " << distinct << '\n';
}

int main(int argc, char** argv) {
  // Kernel cycle counters on by default here, for the reports (off by
  // default in the solver); BEERS_LP_TIMERS follows the solver's switch
  // rule, so 0 / off / false / no measure without them.
  beers::lp::setTimers(beers::lp::envOn("BEERS_LP_TIMERS", true));
  (void)argc;
  (void)argv;
  // From the PR #49 review fixes (review item S9):
  // BEERS_TEST_LP_VERIFY_CROSSCHECK=1 re-runs every answering incremental
  // verification as a full pass (beers::lp::setVerifyCrossCheck) and fails on an
  // incremental accept the full pass rejects, or when no comparison ran.
  const bool crossCheck = std::getenv("BEERS_TEST_LP_VERIFY_CROSSCHECK") != nullptr;
  beers::lp::setVerifyCrossCheck(crossCheck);
  const char* parts = std::getenv("BEERS_TEST_LP_PARTS");
  const std::string sel = parts ? parts : "hand,random,cost,rows,cols,workload";
  if (sel.find("hand") != std::string::npos) {
    testHand();
    testNoiseColumn();
    testLargeCostVerification();
    testResiduePairFeasible();
    testScaledNearDependentFeasible();
    testPrimalCleanupFault();
    testPhase1Release();
    testRatioGroup();
    testRatioPassSmall();
    testStandaloneRecovery();
    testStandaloneSingletons();
    testColdSlackPhase1();
    testSingletonCrash();
    testPerturbFreeAbort();
    testEngineSeed();
    testPerturbColdEntry();
    testBasisRepairShifts();
    testBasisRepairFlagPerSolve();
    testPerturbCosted();
    testRefinePrimal();
    testPriceRowsBitwise();
    testExportRowwiseBitwise();
    testTieLadderGate();
    testTiePinnedGate();
    testToleranceEdges();
    testInfeasibleAtTolerance();
    testFarkasWithinTolerance();
    testFarkasRoundingSkip();
    testFarkasZeroEntryCharge();
    testFarkasSignUncertainEntry();
    testFarkasRayRepair();
    testFarkasUndroppedTolerance();
    testFarkasMassMove();
    testWarmCostEditPhase1();
    testTightCutoff();
    testPrimalToleranceInPlace();
  }
  if (sel.find("limits") != std::string::npos || sel.find("hand") != std::string::npos) {
    testMaximizeTwin();
    testInterruptStatus();
    testIterationCap();
    testExactWeightsAfter();
    testRecoveryChain();
    testTimeLimitOverrun();
  }
  if (sel.find("random") != std::string::npos) {
    testShiftCheckpoint();
    testSeedAndExchange();
    testPhase1Restores();
    testRandom();
  }
  {
    std::set<std::string> tokens;
    std::stringstream ss(sel);
    std::string item;
    while (std::getline(ss, item, ',')) tokens.insert(item);
    if (tokens.count("cost")) testCostEdits();
    if (tokens.count("rows")) testRowEvents();
    if (tokens.count("cols")) testColumnEdits();
    if (tokens.count("costwl")) testCostWorkloads();
  }
  if (sel.find("workload") != std::string::npos) testWorkloads();
  if (crossCheck) {
    const beers::lp::VerifyCrossCheckTotals t = beers::lp::verifyCrossCheckTotals();
    std::cout << "verify cross-check: comparisons=" << t.checks << " unsound=" << t.unsound
              << " conservative=" << t.conservative << '\n';
    check(t.checks > 0, "verify cross-check: no incremental verification answered");
    check(t.unsound == 0, "verify cross-check: incremental accepted what the full pass rejects");
  }
  std::cout << "checks=" << g_checks << " failures=" << g_failures << '\n';
  return g_failures ? 1 : 0;
}
