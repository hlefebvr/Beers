// Inequality strengthening (HPresolve::strengthenInequalities) ends on
// every row, and every row it returns is valid for the original row's
// feasible set.
//
// The loop writes a knapsack row as sum_i r_i z_i >= V over complemented
// integer columns z_i in [0, u_i] and repeatedly takes a cover inequality
// sum_i coef_i z_i >= coverrhs out of it, with coef_i = ceil(min(r_i,
// lambda) / al - small_matrix_value) for the remaining violation lambda and
// one member's reduced cost al.  A member whose coefficient rounds to zero
// is dropped from the cover inequality although it can cover lambda on its
// own, so the inequality cuts off feasible points.  When every coefficient
// is zero, the slack range sum_i coef_i u_i - coverrhs is negative; added
// as a term, its negative product goes into the sum of negligible terms, the
// next pass finds a step of zero and the loop does not end -- in a restarted
// solve, past any time limit.  When only some are zero, the loop ends but
// the returned row cuts off feasible points.
//
// The rows:
// - a cut that a restarted cvs16r128-89_50_50 (mip-lp) carries into the
//   restart presolve: 132 binaries and 78 continuous columns in [0, 1],
//   coefficients in multiples of 1/51, right-hand side 6/51.  At the 110th
//   cover, lambda holds a low part about as large as its high part, and an
//   unnormalized HighsCDouble division gives lambda / al = -0.61 instead of
//   0.99, so both cover members get the coefficient zero.
// - 1e6 x1 + 1.5e6 x2 + y <= 2.5e6 + 1e-4 - g, x binary, y in [0, 1e-4],
//   for g = 5e-4 and 3e-4: lambda is about 1e-9 times the smallest cover
//   coefficient al, both coefficients round to zero and the slack range is
//   -1.  Without the guard the call does not return.
// - a1 x0 + a2 x1 <= rhs, x0 binary, x1 integer in [0, 1000], for (a1, a2,
//   rhs) = (1e5, 5e-5, 1e5), (1e5, 5e-5, 1e5 + 0.01) and (1e6, 2e-5, 1e6):
//   the violation is 1000 a2 (minus 0.01), both columns form the cover, x1's
//   reduced cost is below 1e-3, so al is x0's, and x1's coefficient
//   a2 / a1 <= 5e-10 rounds to zero while x0's rounds to one.  Without the
//   guard the row comes back as a multiple of x0 <= 0, which cuts off
//   x0 = 1, x1 = 0.
// - 3 x1 + 2 x2 + 2 x3 <= 4, x binary: no coefficient exceeds the violation
//   3, so coefficient tightening alone changes nothing; the row changes
//   only through cover steps with coefficients of at least one, which the
//   test asserts.
// - a sweep of random rows with a fixed seed: two to four integer columns
//   (binaries and integers in [0, 3] with coefficients of magnitude 1e-6
//   to 1e6, at most one integer in [0, 1000] with a coefficient of
//   magnitude 1e-6 to 1), so ratios up to 1e12, and up to two continuous
//   columns.
//
// What each assertion guards:
// - strengthenInequalities returns within the deadline: the loop ends.
//   A call that does not return fails the test through the deadline thread
//   instead of waiting for the ctest timeout.
// - the result is kOk, and the column bounds and continuous coefficients
//   are unchanged (the rule changes integer coefficients and the
//   right-hand side only).
// - the returned row is valid: every integer point of the box that the
//   original row admits with some continuous values admits continuous
//   values that satisfy the returned row.  The continuous columns enter
//   both rows with the same coefficients, so their sum t ranges over one
//   interval [tmin, tmax]; for an integer point with activity a.x the
//   original row admits t up to rhs - a.x, and the returned row must hold
//   for the largest such t.  The integer points are enumerated, or for the
//   rows with many columns found by a dynamic program over the original
//   activity on the lattice of the row's coefficients, keeping the largest
//   returned activity per lattice value.

#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

#include "presolve/HPresolve.h"
#include "presolve/HighsPostsolveStack.h"
#include "lp_data/HighsOptions.h"
#include "TestUtil.hpp"

using beers_test::check;

namespace
{
  const double kRhs = 0.11764705882352941;
  // Presolve walks the row in the preorder of its splay tree, and the
  // loop's covers depend on that order.  Built column by column, the tree is
  // a path from the largest index down, so the columns are numbered in the
  // reverse of the order in which the restarted solve walked the row.
  const HighsInt kNumCol = 210;
  struct Entry
  {
    HighsInt col;
    double val;
    int integer;
  };
  const std::vector<Entry> kRow = {
      {0, -0.11764705882352941, 0}, {1, -0.039215686274509803, 0},
      {2, -0.019607843137254902, 0}, {3, -0.07843137254901951, 0},
      {4, -0.058823529411764719, 0}, {5, -0.039215686274509803, 0},
      {6, -0.039215686274509803, 0}, {7, -0.11764705882352941, 0},
      {8, -0.019607843137254902, 0}, {9, -0.058823529411764705, 0},
      {10, -0.019607843137254902, 0}, {11, -0.078431372549019607, 0},
      {12, -0.058823529411764705, 0}, {13, -0.11764705882352941, 0},
      {14, -0.078431372549019621, 0}, {15, -0.078431372549019607, 0},
      {16, -0.019607843137254902, 0}, {17, -0.019607843137254902, 0},
      {18, -0.019607843137254902, 0}, {19, -0.019607843137254902, 0},
      {20, -0.11764705882352941, 0}, {21, -0.019607843137254902, 0},
      {22, -0.019607843137254902, 0}, {23, -0.098039215686274508, 0},
      {24, -0.11764705882352942, 0}, {25, -0.039215686274509803, 0},
      {26, -0.31372549019607859, 0}, {27, -0.019607843137254902, 0},
      {28, -0.019607843137254902, 0}, {29, -0.11764705882352941, 0},
      {30, -0.019607843137254902, 0}, {31, -0.11764705882352941, 0},
      {32, -0.019607843137254902, 0}, {33, -0.11764705882352942, 0},
      {34, -0.078431372549019607, 0}, {35, -0.039215686274509803, 0},
      {36, -0.21568627450980388, 0}, {37, -0.52941176470588247, 0},
      {38, -0.078431372549019607, 0}, {39, 0.019607843137254902, 1},
      {40, 0.019607843137254902, 1}, {41, 0.019607843137254902, 1},
      {42, 0.039215686274509817, 1}, {43, 0.019607843137254902, 1},
      {44, -0.039215686274509803, 0}, {45, -0.17647058823529413, 0},
      {46, -0.039215686274509803, 0}, {47, -0.098039215686274508, 0},
      {48, -0.11764705882352941, 0}, {49, -0.11764705882352941, 0},
      {50, -0.019607843137254902, 0}, {51, -0.078431372549019607, 0},
      {52, -0.019607843137254902, 0}, {53, -0.019607843137254902, 0},
      {54, -0.019607843137254902, 0}, {55, -0.11764705882352941, 0},
      {56, -0.019607843137254902, 0}, {57, -0.039215686274509817, 0},
      {58, -0.019607843137254902, 0}, {59, -0.019607843137254902, 0},
      {60, -0.019607843137254902, 0}, {61, -0.94117647058823539, 0},
      {62, -0.039215686274509803, 0}, {63, -0.15686274509803921, 0},
      {64, -0.15686274509803921, 0}, {65, -0.039215686274509803, 0},
      {66, -0.039215686274509803, 0}, {67, -0.11764705882352941, 0},
      {68, -0.019607843137254902, 0}, {69, -0.94117647058823539, 0},
      {70, -0.019607843137254902, 0}, {71, -0.058823529411764719, 0},
      {72, -0.019607843137254902, 0}, {73, -0.039215686274509803, 0},
      {74, -0.13725490196078433, 0}, {75, -0.13725490196078433, 0},
      {76, -0.11764705882352941, 0}, {77, -0.039215686274509803, 0},
      {78, -0.078431372549019607, 0}, {79, -0.019607843137254902, 0},
      {80, -0.11764705882352941, 0}, {81, -0.039215686274509803, 0},
      {82, -0.039215686274509803, 0}, {83, 0.019607843137254902, 1},
      {84, 0.11764705882352941, 1}, {85, 0.019607843137254902, 1},
      {86, 0.019607843137254902, 1}, {87, 0.058823529411764705, 1},
      {88, 0.019607843137254902, 1}, {89, 0.019607843137254902, 1},
      {90, 0.11764705882352941, 1}, {91, 0.019607843137254902, 1},
      {92, 0.13725490196078433, 1}, {93, 0.039215686274509803, 1},
      {94, 0.019607843137254902, 1}, {95, 0.019607843137254902, 1},
      {96, 0.039215686274509803, 1}, {97, 0.11764705882352941, 1},
      {98, 0.039215686274509803, 1}, {99, 0.019607843137254902, 1},
      {100, 0.019607843137254902, 1}, {101, 0.019607843137254902, 1},
      {102, 0.019607843137254902, 1}, {103, 0.039215686274509803, 1},
      {104, 0.019607843137254902, 1}, {105, 0.019607843137254902, 1},
      {106, 0.13725490196078433, 1}, {107, 0.058823529411764705, 1},
      {108, 0.019607843137254902, 1}, {109, 0.019607843137254902, 1},
      {110, 0.098039215686274508, 1}, {111, 0.019607843137254902, 1},
      {112, 0.11764705882352941, 1}, {113, 0.019607843137254902, 1},
      {114, 0.94117647058823539, 1}, {115, 0.078431372549019621, 1},
      {116, 0.019607843137254902, 1}, {117, 0.019607843137254902, 1},
      {118, 0.019607843137254902, 1}, {119, 0.019607843137254902, 1},
      {120, 0.019607843137254902, 1}, {121, 0.019607843137254902, 1},
      {122, 0.039215686274509803, 1}, {123, 0.019607843137254902, 1},
      {124, 0.019607843137254902, 1}, {125, 0.058823529411764719, 1},
      {126, 0.078431372549019607, 1}, {127, 0.019607843137254902, 1},
      {128, 0.019607843137254902, 1}, {129, 0.13725490196078433, 1},
      {130, 0.52941176470588247, 1}, {131, 0.019607843137254902, 1},
      {132, 0.019607843137254902, 1}, {133, 0.019607843137254902, 1},
      {134, 0.078431372549019607, 1}, {135, 0.019607843137254902, 1},
      {136, 0.039215686274509803, 1}, {137, 0.11764705882352941, 1},
      {138, 0.11764705882352941, 1}, {139, 0.019607843137254902, 1},
      {140, 0.019607843137254902, 1}, {141, 0.098039215686274508, 1},
      {142, 0.039215686274509817, 1}, {143, 0.11764705882352941, 1},
      {144, 0.11764705882352941, 1}, {145, 0.11764705882352941, 1},
      {146, 0.11764705882352941, 1}, {147, 0.11764705882352941, 1},
      {148, 0.11764705882352941, 1}, {149, 0.058823529411764705, 1},
      {150, 0.11764705882352941, 1}, {151, 0.11764705882352941, 1},
      {152, 0.11764705882352941, 1}, {153, 0.11764705882352941, 1},
      {154, 0.11764705882352941, 1}, {155, 0.11764705882352941, 1},
      {156, 0.11764705882352941, 1}, {157, 0.019607843137254902, 1},
      {158, 0.11764705882352941, 1}, {159, 0.039215686274509803, 1},
      {160, 0.11764705882352941, 1}, {161, 0.058823529411764705, 1},
      {162, 0.019607843137254902, 1}, {163, 0.019607843137254902, 1},
      {164, 0.019607843137254902, 1}, {165, 0.13725490196078433, 1},
      {166, 0.11764705882352941, 1}, {167, 0.039215686274509803, 1},
      {168, 0.019607843137254902, 1}, {169, 0.039215686274509803, 1},
      {170, 0.039215686274509803, 1}, {171, 0.11764705882352941, 1},
      {172, 0.019607843137254902, 1}, {173, 0.078431372549019607, 1},
      {174, 0.019607843137254902, 1}, {175, 0.019607843137254902, 1},
      {176, 0.019607843137254902, 1}, {177, 0.11764705882352941, 1},
      {178, 0.019607843137254902, 1}, {179, 0.098039215686274508, 1},
      {180, 0.019607843137254902, 1}, {181, 0.019607843137254902, 1},
      {182, 0.019607843137254902, 1}, {183, 0.058823529411764705, 1},
      {184, 0.019607843137254902, 1}, {185, 0.11764705882352941, 1},
      {186, 0.058823529411764705, 1}, {187, 0.019607843137254902, 1},
      {188, 0.019607843137254902, 1}, {189, 0.019607843137254902, 1},
      {190, 0.039215686274509803, 1}, {191, 0.019607843137254902, 1},
      {192, 0.54901960784313741, 1}, {193, 0.019607843137254902, 1},
      {194, 0.019607843137254902, 1}, {195, 0.019607843137254902, 1},
      {196, 0.019607843137254902, 1}, {197, 0.11764705882352941, 1},
      {198, 0.11764705882352941, 1}, {199, 0.11764705882352941, 1},
      {200, 0.019607843137254902, 1}, {201, 0.15686274509803921, 1},
      {202, 0.019607843137254902, 1}, {203, 0.92156862745098034, 1},
      {204, 0.019607843137254902, 1}, {205, 0.019607843137254902, 1},
      {206, 0.39215686274509803, 1}, {207, 0.019607843137254902, 1},
      {208, 0.039215686274509803, 1}, {209, 0.11764705882352941, 1},
  };

  // One row  sum_j val_j x_j <= rhs  with the columns in index order.
  struct Column
  {
    double val;
    double lower;
    double upper;
    bool integer;
  };
  struct Case
  {
    std::string name;
    std::vector<Column> cols;
    double rhs;
    // every integer coefficient is a multiple of unit; 0: enumerate the
    // integer points
    double unit;
  };

  Case restartCut()
  {
    Case c;
    c.name = "restart cut";
    c.cols.assign(kNumCol, Column{0.0, 0.0, 1.0, false});
    for (const Entry& e : kRow)
      c.cols[e.col] = Column{e.val, 0.0, 1.0, e.integer != 0};
    c.rhs = kRhs;
    c.unit = 1.0 / 51.0;
    return c;
  }

  Case hugeCover(double gap)
  {
    Case c;
    c.name = "huge cover, gap " + std::to_string(gap);
    c.cols = {Column{1e6, 0.0, 1.0, true}, Column{1.5e6, 0.0, 1.0, true},
              Column{1.0, 0.0, 1e-4, false}};
    c.rhs = 2.5e6 + 1e-4 - gap;
    c.unit = 0.0;
    return c;
  }

  Case mixedCover(double a1, double a2, double rhs)
  {
    Case c;
    c.name = "mixed cover " + std::to_string(a1) + " x0 + " +
             std::to_string(a2) + " x1 <= " + std::to_string(rhs);
    c.cols = {Column{a1, 0.0, 1.0, true}, Column{a2, 0.0, 1000.0, true}};
    c.rhs = rhs;
    c.unit = 0.0;
    return c;
  }

  Case coverSteps()
  {
    Case c;
    c.name = "cover steps";
    c.cols = {Column{3.0, 0.0, 1.0, true}, Column{2.0, 0.0, 1.0, true},
              Column{2.0, 0.0, 1.0, true}};
    c.rhs = 4.0;
    c.unit = 0.0;
    return c;
  }

  // Random rows; the row's right-hand side lies strictly between its
  // smallest and largest activity, so it is feasible and not redundant.
  std::vector<Case> sweep(int count)
  {
    std::mt19937 rng(20261213);
    auto uniform = [&](double a, double b) {
      return std::uniform_real_distribution<double>(a, b)(rng);
    };
    auto pick = [&](int a, int b) {
      return std::uniform_int_distribution<int>(a, b)(rng);
    };
    std::vector<Case> cases;
    while ((int)cases.size() < count)
      {
        Case c;
        c.name = "sweep row " + std::to_string(cases.size());
        c.unit = 0.0;
        double minact = 0.0;
        double maxact = 0.0;
        const int numint = pick(2, 4);
        const int numcont = pick(0, 2);
        bool wide = false;
        for (int j = 0; j < numint + numcont; ++j)
          {
            const bool integer = j < numint;
            const int kind = pick(0, 2);
            double upper = 1.0;
            if (!integer)
              upper = std::pow(10.0, uniform(-5.0, 0.0));
            else if (kind == 1)
              upper = 3.0;
            else if (kind == 2 && !wide)
              {
                // one wide integer per row keeps the enumeration small
                upper = 1000.0;
                wide = true;
              }
            // the wide integer gets a small coefficient, so that it can
            // join a cover beside a column with a coefficient up to 1e12
            // times larger
            double val = std::pow(
                10.0, !integer          ? uniform(-4.0, 2.0)
                      : upper == 1000.0 ? uniform(-6.0, 0.0)
                                        : uniform(-6.0, 6.0));
            if (pick(0, 3) == 0) val = -val;
            c.cols.push_back(Column{val, 0.0, upper, integer});
            minact += std::min(0.0, val * upper);
            maxact += std::max(0.0, val * upper);
          }
        // the gap to the largest activity spans many orders of magnitude
        const double gap =
            std::min((maxact - minact) * uniform(0.0, 1.0),
                     std::pow(10.0, uniform(-6.0, 6.0)));
        c.rhs = maxact - gap;
        if (!(c.rhs > minact && c.rhs < maxact - 1e-6)) continue;
        cases.push_back(c);
      }
    return cases;
  }

  // Runs fn on a worker; a call that does not return fails the test after
  // the deadline instead of hanging it.
  void withDeadline(const std::string& what, const std::function<void()>& fn)
  {
    std::mutex m;
    std::condition_variable cv;
    bool done = false;
    std::thread worker([&] {
      fn();
      std::lock_guard<std::mutex> lock(m);
      done = true;
      cv.notify_all();
    });
    std::unique_lock<std::mutex> lock(m);
    if (!cv.wait_for(lock, std::chrono::seconds(20), [&] { return done; }))
      {
        std::fprintf(stderr, "FAIL: %s: did not return in 20 s\n",
                     what.c_str());
        std::fflush(nullptr);
        std::_Exit(1);
      }
    lock.unlock();
    worker.join();
  }

  // The largest excess of the returned row over the integer points the
  // original row admits; the integer points are enumerated or, with a
  // lattice unit, searched by the dynamic program.
  struct Validity
  {
    long long points = 0;
    double excess = -kHighsInf;
  };

  Validity checkRow(const Case& c, const std::vector<double>& val,
                    double rhs, double tmin, double tmax)
  {
    const HighsInt n = (HighsInt)c.cols.size();
    // original activity -> largest returned activity; keyed by lattice
    // value, or by point number when enumerating
    std::map<long long, std::pair<double, double>> best = {{0, {0.0, 0.0}}};
    for (HighsInt j = 0; j < n; ++j)
      {
        const Column& col = c.cols[j];
        if (!col.integer) continue;
        std::map<long long, std::pair<double, double>> next;
        long long count = 0;
        for (const auto& entry : best)
          for (double x = col.lower; x <= col.upper; x += 1.0)
            {
              const double orig = entry.second.first + col.val * x;
              const double ret = entry.second.second + val[j] * x;
              const long long k =
                  c.unit > 0.0 ? std::llround(orig / c.unit) : count++;
              auto it = next.find(k);
              if (it == next.end() || ret > it->second.second)
                next[k] = {orig, ret};
            }
        best = std::move(next);
      }
    Validity v;
    for (const auto& entry : best)
      {
        const double orig = entry.second.first;
        if (orig + tmin > c.rhs) continue;
        ++v.points;
        const double t = std::min(tmax, c.rhs - orig);
        v.excess = std::max(v.excess, entry.second.second + t - rhs);
      }
    return v;
  }

  struct Outcome
  {
    bool ok = false;
    HighsInt num_strengthened = -1;
    bool same = false;
    bool lessEqual = false;
    Validity validity;
    double tol = 0.0;
  };

  // Runs the rule on the row and checks the returned row against it.
  Outcome strengthen(const Case& c)
  {
    const HighsInt n = (HighsInt)c.cols.size();
    HighsLp lp;
    lp.num_col_ = n;
    lp.num_row_ = 1;
    lp.col_cost_.assign(n, 0.0);
    lp.row_lower_ = {-kHighsInf};
    lp.row_upper_ = {c.rhs};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.num_col_ = n;
    lp.a_matrix_.num_row_ = 1;
    lp.a_matrix_.start_.assign(n + 1, 0);
    for (HighsInt j = 0; j < n; ++j)
      {
        const Column& col = c.cols[j];
        lp.col_lower_.push_back(col.lower);
        lp.col_upper_.push_back(col.upper);
        lp.integrality_.push_back(col.integer ? HighsVarType::kInteger
                                              : HighsVarType::kContinuous);
        lp.a_matrix_.start_[j] = (HighsInt)lp.a_matrix_.index_.size();
        if (col.val != 0.0)
          {
            lp.a_matrix_.index_.push_back(0);
            lp.a_matrix_.value_.push_back(col.val);
          }
      }
    lp.a_matrix_.start_[n] = (HighsInt)lp.a_matrix_.index_.size();

    Outcome out;
    HighsOptions options;
    options.output_flag = false;
    presolve::HPresolve presolve;
    const std::vector<HighsVarType> integrality = lp.integrality_;
    if (!presolve.okSetInput(lp, options, -1)) return out;
    // The LP entry point declares every column continuous; the rule reads
    // the integrality from the model, so the MIP's is put back.
    lp.integrality_ = integrality;
    presolve::HighsPostsolveStack stack;
    stack.initializeIndexMaps(1, n);
    const auto result =
        presolve.strengthenInequalities(stack, out.num_strengthened);
    out.ok = result == std::decay<decltype(result)>::type::kOk;

    // The returned row and bounds.
    std::vector<HighsInt> index;
    std::vector<double> value;
    presolve.getRowEntries(0, index, value);
    std::vector<double> val(n, 0.0);
    for (size_t k = 0; k < index.size(); ++k) val[index[k]] = value[k];
    const double rhs = lp.row_upper_[0];
    out.lessEqual = lp.row_lower_[0] == -kHighsInf && std::isfinite(rhs);
    out.same = true;
    double tmin = 0.0;
    double tmax = 0.0;
    double scale = std::fabs(c.rhs) + std::fabs(rhs);
    for (HighsInt j = 0; j < n; ++j)
      {
        const Column& col = c.cols[j];
        out.same = out.same && lp.col_lower_[j] == col.lower &&
                   lp.col_upper_[j] == col.upper &&
                   (col.integer || val[j] == col.val);
        scale +=
            std::fabs(col.val) * col.upper + std::fabs(val[j]) * col.upper;
        if (col.integer) continue;
        tmin += std::min(col.val * col.lower, col.val * col.upper);
        tmax += std::max(col.val * col.lower, col.val * col.upper);
      }
    out.validity = checkRow(c, val, rhs, tmin, tmax);
    out.tol = 1e-7 + 1e-12 * scale;
    return out;
  }

  Outcome runCase(const Case& c)
  {
    Outcome out;
    withDeadline(c.name, [&] { out = strengthen(c); });
    check(out.ok, c.name + ": strengthenInequalities returns kOk");
    check(out.lessEqual, c.name + ": the returned row is a <= row");
    check(out.same,
          c.name + ": bounds and continuous coefficients are unchanged");
    check(out.validity.points > 0,
          c.name + ": the original row has integer points");
    std::printf("      %s: %lld points, %d entries strengthened, largest "
                "excess %.3g (tolerance %.3g)\n",
                c.name.c_str(), out.validity.points,
                (int)out.num_strengthened, out.validity.excess, out.tol);
    check(out.validity.excess <= out.tol,
          c.name + ": the returned row is valid");
    return out;
  }
}  // namespace

int main()
{
  {
    const Case c = restartCut();
    HighsInt nnz = 0;
    for (const Column& col : c.cols) nnz += col.val != 0.0;
    check(nnz == 210, "the restart cut has its 210 columns");
  }
  for (const Case& c : {restartCut(), hugeCover(5e-4), hugeCover(3e-4),
                        mixedCover(1e5, 5e-5, 1e5),
                        mixedCover(1e5, 5e-5, 1e5 + 0.01),
                        mixedCover(1e6, 2e-5, 1e6)})
    runCase(c);

  const Outcome steps = runCase(coverSteps());
  check(steps.num_strengthened > 0,
        "cover steps: the row changes, so a cover step was taken");

  // The sweep runs on one worker; each row's checks are tallied there.
  const std::vector<Case> rows = sweep(2000);
  int invalid = 0;
  int failed = 0;
  int changed = 0;
  withDeadline("sweep", [&] {
    for (const Case& c : rows)
      {
        const Outcome out = strengthen(c);
        if (!out.ok || !out.lessEqual || !out.same ||
            out.validity.points == 0)
          {
            if (++failed <= 5)
              std::fprintf(stderr, "      %s: rule or setup failed\n",
                           c.name.c_str());
            continue;
          }
        if (out.num_strengthened > 0) ++changed;
        if (out.validity.excess > out.tol && ++invalid <= 5)
          std::fprintf(stderr,
                       "      %s: excess %.3g over tolerance %.3g\n",
                       c.name.c_str(), out.validity.excess, out.tol);
      }
  });
  std::printf("      sweep: %d rows, %d strengthened, %d invalid, %d failed\n",
              (int)rows.size(), changed, invalid, failed);
  check(failed == 0, "sweep: every row returns kOk with unchanged bounds");
  check(changed > 0, "sweep: some rows are strengthened");
  check(invalid == 0, "sweep: every returned row is valid");
  return beers_test::failures == 0 ? 0 : 1;
}
