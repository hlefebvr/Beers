// Inequality strengthening (HPresolve::strengthenInequalities) ends on a
// row whose cover loop builds a remaining violation lambda as a difference
// of nearly equal extended-precision sums.
//
// The row is a cut that a restarted cvs16r128-89_50_50 (mip-lp) carries into
// the restart presolve: 132 binaries and 78 continuous columns in [0, 1],
// coefficients in multiples of 1/51, right-hand side 6/51.  At the 110th
// cover, lambda holds a low part about as large as its high part.  The
// HighsCDouble division does not renormalize, so lambda / al came out as
// -0.61 instead of 0.99: both cover members got the coefficient zero, the
// step took the whole remaining violation (maxviolation 7.82 -> 0) and the
// new slack term's range was -1.  Its negative product went into the sum of
// negligible terms, the loop condition stayed true with a step of zero, and
// the loop never ended -- in the restarted solve, past any time limit.
//
// What each assertion guards:
// - strengthenInequalities returns within the deadline: the loop ends.
//   Without the fix the call never returns; the deadline thread then fails
//   the test instead of waiting for the ctest timeout.
// - the result is kOk.

#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <mutex>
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
}  // namespace

int main()
{
  const HighsInt n = kNumCol;
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = 1;
  lp.col_cost_.assign(n, 0.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {kRhs};
  lp.integrality_.assign(n, HighsVarType::kContinuous);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = n;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_.assign(n + 1, 0);
  size_t k = 0;
  for (HighsInt j = 0; j < n; ++j)
    {
      lp.a_matrix_.start_[j] = (HighsInt)lp.a_matrix_.index_.size();
      if (k < kRow.size() && kRow[k].col == j)
        {
          lp.a_matrix_.index_.push_back(0);
          lp.a_matrix_.value_.push_back(kRow[k].val);
          if (kRow[k].integer) lp.integrality_[j] = HighsVarType::kInteger;
          ++k;
        }
    }
  lp.a_matrix_.start_[n] = (HighsInt)lp.a_matrix_.index_.size();
  check(k == kRow.size() && k == 210, "the row has its 210 columns");

  HighsOptions options;
  options.output_flag = false;
  presolve::HPresolve presolve;
  const std::vector<HighsVarType> integrality = lp.integrality_;
  check(presolve.okSetInput(lp, options, -1), "presolve takes the row");
  // The LP entry point declares every column continuous; the rule reads the
  // integrality from the model, so the MIP's is put back.
  lp.integrality_ = integrality;
  presolve::HighsPostsolveStack stack;
  stack.initializeIndexMaps(1, n);

  // The call runs on a worker; a call that does not return fails the test
  // after the deadline instead of hanging it.
  std::mutex m;
  std::condition_variable cv;
  bool done = false;
  bool ok = false;
  HighsInt num_strengthened = -1;
  std::thread worker([&] {
    const auto result = presolve.strengthenInequalities(stack, num_strengthened);
    std::lock_guard<std::mutex> lock(m);
    ok = result == std::decay<decltype(result)>::type::kOk;
    done = true;
    cv.notify_all();
  });
  {
    std::unique_lock<std::mutex> lock(m);
    if (!cv.wait_for(lock, std::chrono::seconds(20), [&] { return done; }))
      {
        std::fprintf(stderr,
                     "FAIL: strengthenInequalities did not return in 20 s\n");
        std::fflush(nullptr);
        std::_Exit(1);
      }
  }
  worker.join();
  check(ok, "strengthenInequalities returns kOk");
  return beers_test::failures == 0 ? 0 : 1;
}
