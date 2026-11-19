// HighsDomain::getScanWork, the lambda-probe gates' work unit: one
// propagate() over a known row raises it by the getPropWork delta plus the
// row's entries, and a complementarity pair examined counts
// kScanWorkPerPair entries (getPropWork books the row and the pair as one
// unit each).
#include <memory>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

namespace {
// x0, x1, x2, d in [0, 10]; rows x0 + x1 + x2 + d <= 2 (four entries)
// and x1 + x2 <= 100 (no x0); the pair (x2, d).  Raising x0's lower bound
// to 1 queues the first row only; its propagation lowers the upper bounds
// of x0 to 2 and of x1, x2 and d to 1, which queues no row, and the pair
// scan after it deduces nothing.
HighsLp model(bool pair) {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 0, 0, 0};
  lp.col_lower_ = {0, 0, 0, 0};
  lp.col_upper_ = {10, 10, 10, 10};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {2, 100};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 4;
  lp.a_matrix_.num_row_ = 2;
  lp.a_matrix_.start_ = {0, 1, 3, 5, 6};
  lp.a_matrix_.index_ = {0, 0, 1, 0, 1, 0};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1};
  if (pair) lp.bilevel_.pairs.emplace_back(2, 3);
  return lp;
}

void propagateOnce(bool pair) {
  using beers_test::check;
  HighsCallback callback(nullptr);
  HighsOptions options;
  options.output_flag = false;
  HighsLp lp = model(pair);
  HighsSolution solution;
  HighsMipSolver mip(callback, options, lp, solution);
  mip.mipdata_.reset(new HighsMipSolverData(mip));
  mip.mipdata_->feastol = options.mip_feasibility_tolerance;
  mip.mipdata_->epsilon = options.small_matrix_value;
  mip.mipdata_->setupDomainPropagation();
  HighsDomain& dom = mip.mipdata_->getDomain();
  const int64_t prop0 = dom.getPropWork();
  const int64_t scan0 = dom.getScanWork();
  dom.changeBound({1.0, 0, HighsBoundType::kLower},
                  HighsDomain::Reason::unspecified());
  dom.propagate();
  check(!dom.infeasible(), "the propagation stays feasible");
  check(dom.getDomainChangeStack().size() == 5 && dom.col_upper_[0] == 2 &&
            dom.col_upper_[1] == 1 && dom.col_upper_[2] == 1 &&
            dom.col_upper_[3] == 1,
        "the row deduces the four upper bounds, the pair nothing");
  const int64_t prop = dom.getPropWork() - prop0;
  const int64_t scan = dom.getScanWork() - scan0;
  const int64_t pairs = pair ? 1 : 0;
  std::printf("pair=%d prop work %lld scan work %lld\n", int(pair),
              (long long)prop, (long long)scan);
  // getPropWork: x0's lower-bound change (one entry), the row, the four
  // upper-bound changes (2 + 2 + 1 + 1 entries) and the pair
  check(prop == 8 + pairs, "getPropWork books the expected events");
  check(scan == prop + 4 + (HighsDomain::kScanWorkPerPair - 1) * pairs,
        "getScanWork adds the row's entries and weights the pair");
}
}  // namespace

int main() {
  propagateOnce(false);
  propagateOnce(true);
  return beers_test::failures ? 1 : 0;
}
